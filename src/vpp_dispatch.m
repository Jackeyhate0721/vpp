function res = vpp_dispatch(D, P_load, f_pv, f_wp, price, cfg)
% VPP_DISPATCH  Economic dispatch of a virtual power plant over 24 hours.
%
%   res = vpp_dispatch(D, P_load, f_pv, f_wp, price, cfg)
%
%   Minimises total daily operating cost over the horizon, dispatching
%   battery energy storage to charge during cheap / surplus intervals and
%   discharge during expensive ones.  Solved as a single linear program with
%   linprog.
%
%   The branch-flow limits are enforced inside the LP using the DC-flow
%   sensitivity matrix from network_build, so the optimal schedule is feasible
%   on the physical network rather than merely checked afterwards.
%
%   Inputs
%     D       : system data from ieee33_data()
%     P_load  : D.T x n_buses, load in MW
%     f_pv    : D.T x 1, PV capacity factor
%     f_wp    : D.T x 1, wind capacity factor
%     price   : D.T x 1, CNY/kWh
%     cfg     : optional struct with fields
%                 mode        : 'optimal' | 'baseline'
%                 dr_share    : fraction of load that is demand-responsive
%                 price_elast : shiftable-load response to tariff spread (per CNY/kWh)
%                 peak_charge : daily demand charge (CNY/kW)
%                 carbon_on   : logical, include the carbon term in the cost
%
%   Outputs (all aggregates are D.T x 1; see the docstring at the end)
%     res.cost          total daily cost, CNY
%     res.P_ess_ch, res.P_ess_dis : D.T x 1, MW
%     res.soc           D.T x 1, aggregate state of charge
%     res.P_ess_ch_unit, res.P_ess_dis_unit : D.T x 1, per-BESS share, MW
%     res.P_pv, res.P_wp  D.T x 1, MW
%     res.P_buy, res.P_sell D.T x 1, MW (aggregate grid exchange)
%     res.p_energy      D.T x 1, total consumption, MW
%     res.ess_use       D.T x 1, aggregate storage throughput, MW
%     res.peak_buy      MW, maximum hourly import
%     res.import_energy MWh, net grid import
%
%   Note on per-unit dispatch: the four BESS units are dispatched as a single
%   aggregate and pro-rated by power rating, so *_unit is one unit's share,
%   not four independently constrained buses.  See the README limitation list.

    if nargin < 6 || isempty(cfg)
        cfg = struct();
    end
    if ~isfield(cfg, 'mode')
        cfg.mode = 'optimal';
    end
    if ~isfield(cfg, 'carbon_on')
        cfg.carbon_on = false;
    end

    if ~isfield(cfg, 'dr_share'), cfg.dr_share = 0; end
    if ~isfield(cfg, 'price_elast'), cfg.price_elast = 0; end
    if ~isfield(cfg, 'peak_charge'), cfg.peak_charge = 0; end
    validateattributes(cfg.dr_share, {'numeric'}, {'scalar','>=',0,'<=',1});
    validateattributes(cfg.price_elast, {'numeric'}, {'scalar','finite','nonnegative'});
    validateattributes(cfg.peak_charge, {'numeric'}, {'scalar','finite','nonnegative'});
    T = D.T;
    dt = D.dt;
    n_buses = D.n_buses;
    nb = D.n_branches;

    % --- Renewable output, MW -------------------------------------------
    P_pv = zeros(T, 1);
    P_wp = zeros(T, 1);
    for j = 1:numel(D.dg.pv_pmax)
        P_pv = P_pv + D.dg.pv_pmax(j) * f_pv;
    end
    for j = 1:numel(D.dg.wp_pmax)
        P_wp = P_wp + D.dg.wp_pmax(j) * f_wp;
    end
    P_ren = P_pv + P_wp;

    % --- Aggregate energy storage, MWh ----------------------------------
    E_tot = sum(D.ess.energy);
    E_min = D.ess.soc_min * E_tot;
    E_max = D.ess.soc_max * E_tot;
    E_0 = D.ess.soc_init * E_tot;

    % --- Variable vector: ch | dis | buy | sell | E | shift in | shift out | peak
    nvar = 7 * T + 1;
    idx_ch   = @(t) t;
    idx_dis  = @(t) T + t;
    idx_buy  = @(t) 2*T + t;
    idx_sell = @(t) 3*T + t;
    idx_E    = @(t) 4*T + t;

    idx_in   = @(t) 5*T + t;
    idx_out  = @(t) 6*T + t;
    idx_peak = nvar;

    % --- Objective, CNY -------------------------------------------------
    % Energy accumulated below is in MWh; prices are CNY/kWh, so each hourly
    % term carries the explicit 1000 * dt conversion.  Without it every
    % currency figure in the study is 1000x too small.
    KWH_PER_MWH = 1000;
    f = zeros(nvar, 1);
    f(idx_buy(1:T))  = price * KWH_PER_MWH * dt;
    f(idx_sell(1:T)) = -price * D.market.sell_discount * KWH_PER_MWH * dt;
    f(idx_ch(1:T))   = D.ess.cycle_cost * KWH_PER_MWH * dt;
    f(idx_dis(1:T))  = D.ess.cycle_cost * KWH_PER_MWH * dt;
    f(idx_peak) = 1000 * cfg.peak_charge;
    if cfg.carbon_on
        carbon = D.market.carbon_price * D.market.carbon_intensity * 1000; % CNY/MWh
        f(idx_buy(1:T)) = f(idx_buy(1:T)) + carbon * dt;
    end

    % --- Power balance: load + ch = ren + dis + buy - sell --------------
    p_energy = sum(P_load, 2);
    Aeq = zeros(T, nvar);
    beq = zeros(T, 1);
    for t = 1:T
        Aeq(t, idx_ch(t))   = -1;
        Aeq(t, idx_dis(t))  = 1;
        Aeq(t, idx_buy(t))  = 1;
        Aeq(t, idx_sell(t)) = -1;
        Aeq(t, idx_in(t))   = -1;
        Aeq(t, idx_out(t))  = 1;
        beq(t) = p_energy(t) - P_ren(t);
    end

    % --- SOC recursion: E(t) = E(t-1) + eff_ch*ch*dt - dis*dt/eff_dis ---
    Aeq_s = zeros(T, nvar);
    beq_s = zeros(T, 1);
    Aeq_s(1, idx_E(1))   = 1;
    Aeq_s(1, idx_ch(1))  = -D.ess.eff_ch * dt;
    Aeq_s(1, idx_dis(1)) = dt / D.ess.eff_dis;
    beq_s(1) = E_0;
    for t = 2:T
        Aeq_s(t, idx_E(t))     = 1;
        Aeq_s(t, idx_E(t - 1)) = -1;
        Aeq_s(t, idx_ch(t))    = -D.ess.eff_ch * dt;
        Aeq_s(t, idx_dis(t))   = dt / D.ess.eff_dis;
    end

    shift_balance = zeros(1, nvar);
    shift_balance(idx_in(1:T)) = dt;
    shift_balance(idx_out(1:T)) = -dt;
    Aeq = [Aeq; Aeq_s; shift_balance];
    beq = [beq; beq_s; 0];

    % --- Branch-flow constraints from the shared PTDF -------------------
    %   F_k(t) = F_fix(k,t) + A_sens(k, ess_bus) * (dis(t) - ch(t))
    %   |F_k(t)| <= cap(k)   for all branches and hours
    %
    % Flexible demand is distributed using the feeder's rated load shares.
    net = network_build(D);
    ess_bus_1b = D.ess.buses + 1;
    % Sensitivity of each branch flow to a 1 MW change in aggregate storage
    % power, pro-rated across the four units by power rating.  Stored as a
    % 1 x nb row because each LP constraint row indexes the single dis / ch
    % variable once per branch.
    w_ess = (D.ess.power / sum(D.ess.power));     % n_ess x 1
    A_flow = (net.A_sens(:, ess_bus_1b) * w_ess)';   % 1 x nb

    % Fixed injection per hour: -load + DG at its buses.
    Aineq = zeros(2 * nb * T, nvar);
    bineq = zeros(2 * nb * T, 1);
    Ffix = zeros(nb, T);
    load_share = D.load_kw(:) / sum(D.load_kw);
    A_load = net.A_sens * load_share;
    for t = 1:T
        P_fixed = -P_load(t, :).';
        for j = 1:numel(D.dg.pv_buses)
            P_fixed(D.dg.pv_buses(j) + 1) = ...
                P_fixed(D.dg.pv_buses(j) + 1) + ...
                P_pv(t) * (D.dg.pv_pmax(j) / sum(D.dg.pv_pmax));
        end
        for j = 1:numel(D.dg.wp_buses)
            P_fixed(D.dg.wp_buses(j) + 1) = ...
                P_fixed(D.dg.wp_buses(j) + 1) + ...
                P_wp(t) * (D.dg.wp_pmax(j) / sum(D.dg.wp_pmax));
        end
        Ffix(:, t) = net.A_sens * P_fixed;   % load + DG flow, storage off
    end

    for t = 1:T
        base = 2 * nb * (t - 1) + 1;
        % Each branch k gets its own inequality row.  The dis and ch
        % sensitivities are the k-th entries of A_flow.
        for k = 1:nb
            row = zeros(1, nvar);
            row(idx_dis(t)) = A_flow(k);
            row(idx_ch(t))  = -A_flow(k);
            row(idx_in(t))  = -A_load(k);
            row(idx_out(t)) = A_load(k);
            Aineq(base + k - 1, :)       = row;     %  F_k <= cap_k - Ffix_k
            Aineq(base + nb + k - 1, :)  = -row;    % -F_k <= cap_k + Ffix_k
            bineq(base + k - 1)          = net.cap_mva(k) - Ffix(k, t);
            bineq(base + nb + k - 1)     = net.cap_mva(k) + Ffix(k, t);
        end
    end

    if cfg.peak_charge > 0
        peak_rows = zeros(T, nvar);
        peak_rows(:, idx_buy(1:T)) = eye(T);
        peak_rows(:, idx_peak) = -1;
        Aineq = [Aineq; peak_rows];
        bineq = [bineq; zeros(T, 1)];
    end

    % --- Bounds ---------------------------------------------------------
    lb = zeros(nvar, 1);
    ub = inf(nvar, 1);
    Pmax_total = sum(D.ess.power);
    ub(idx_ch(1:T))   = Pmax_total;
    ub(idx_dis(1:T))  = Pmax_total;
    ub(idx_buy(1:T))  = 100;
    ub(idx_sell(1:T)) = 100;
    ub(idx_E(1:T))    = E_max;
    lb(idx_E(1:T))    = E_min;
    response = min(1, cfg.price_elast * (max(price) - min(price)));
    flexible_load = cfg.dr_share * response * p_energy;
    used = load_share > 0;
    available = min(P_load(:, used) ./ load_share(used).', [], 2);
    ub(idx_in(1:T)) = flexible_load .* (price <= D.price_valley_max);
    ub(idx_out(1:T)) = min(flexible_load, available) .* (price >= D.price_peak_min);
    if cfg.peak_charge == 0
        ub(idx_peak) = 0;
    end
    % Terminal SOC returns to its initial value (cyclic horizon).
    lb(idx_E(T)) = E_0;
    ub(idx_E(T)) = E_0;

    % --- Solve ----------------------------------------------------------
    opts = optimoptions('linprog', 'Display', 'off', 'Algorithm', 'dual-simplex');

    res.P_shift = zeros(T, 1);
    if strcmp(cfg.mode, 'baseline')
        % Baseline: no storage dispatch, grid follows net load directly.
        net = p_energy - P_ren;
        res.P_buy  = max(net, 0);
        res.P_sell = max(-net, 0);
        res.cost = sum(res.P_buy .* price) - ...
                   sum(res.P_sell .* price * D.market.sell_discount);
        res.cost = res.cost * KWH_PER_MWH * dt + 1000 * cfg.peak_charge * max(res.P_buy);
        if cfg.carbon_on
            res.cost = res.cost + carbon * dt * sum(res.P_buy);
        end
        res.P_ess_ch = zeros(T, 1);
        res.P_ess_dis = zeros(T, 1);
        res.soc = repmat(D.ess.soc_init, T, 1);
    else
        [xopt, fval, exitflag, output] = linprog(f, Aineq, bineq, Aeq, beq, lb, ub, opts);
        if exitflag <= 0
            error('vpp_dispatch:linprog_failed', ...
                ['linprog did not solve the dispatch problem (exitflag = %d): %s'], ...
                exitflag, output.message);
        end
        if isempty(fval) || ~isfinite(fval)
            error('vpp_dispatch:linprog_failed', ...
                'linprog returned no finite objective value.');
        end

        res.cost = fval;
        res.P_ess_ch = xopt(idx_ch(1:T));
        res.P_ess_dis = xopt(idx_dis(1:T));
        res.soc = xopt(idx_E(1:T)) / E_tot;
        res.P_buy = xopt(idx_buy(1:T));
        res.P_sell = xopt(idx_sell(1:T));
        res.P_shift = xopt(idx_in(1:T)) - xopt(idx_out(1:T));
    end

    res.P_pv = P_pv;
    res.P_wp = P_wp;
    res.P_load = P_load + res.P_shift * load_share.';
    res.p_energy = sum(res.P_load, 2);
    res.P_shift_load = res.P_shift * load_share.';
    res.dr_shifted_mwh = sum(max(res.P_shift, 0)) * dt;
    res.peak_charge = cfg.peak_charge;
    res.carbon_on = cfg.carbon_on;
    res.P_ren = P_ren;
    res.ess_use = res.P_ess_ch + res.P_ess_dis;
    res.peak_buy = max(res.P_buy);
    res.import_energy = sum(res.P_buy - res.P_sell) * dt;   % MWh net import
    res.charge_energy = sum(res.P_ess_ch) * dt;              % MWh charged
    res.cycle_cost_cny = D.ess.cycle_cost * KWH_PER_MWH * dt * ...
        (sum(res.P_ess_ch) + sum(res.P_ess_dis));

    % Per-BESS allocation, pro-rated by power rating (all four identical).
    w = D.ess.power / sum(D.ess.power);
    res.P_ess_ch_unit = res.P_ess_ch .* w(1);
    res.P_ess_dis_unit = res.P_ess_dis .* w(1);

end
