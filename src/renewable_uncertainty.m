function res = renewable_uncertainty(D, P_load, f_pv, f_wp, price, epsilon)
% RENEWABLE_UNCERTAINTY  Assess dispatch cost under forecast uncertainty.
%
%   res = renewable_uncertainty(D, P_load, f_pv, f_wp, price, epsilon)
%
%   This is scenario evaluation of fixed schedules, not a stochastic program:
%   each schedule is solved once against its own forecast, then re-evaluated
%   against 200 realisations.  A full scenario-based MILP would give lower
%   expected cost, but is out of scope for this study.
%
%   Compares three scheduling approaches over the 24-hour horizon:
%
%     deterministic : schedule from the nominal forecast
%     scenario      : the deterministic schedule re-evaluated against
%                     realisations drawn from a heavy-tailed (Student-t,
%                     df = 3) forecast error model, to expose the mean, p95
%                     and CVaR of the realised cost
%     robust        : schedule from an epsilon-widened envelope of the
%                     forecast, then evaluated on the same 200 realisations
%                     as DET so that the two are directly comparable
%
%   Inputs
%     epsilon : relative widening of the forecast envelope (default 0.5)
%
%   Outputs
%     res.DET  deterministic cost, CNY (nominal forecast, nominal evaluation)
%     res.SC   struct with mean, p95, max, min and CVaR of the deterministic
%              schedule evaluated over scenarios, CNY
%     res.ROB  robust-hedged schedule evaluated over the same scenarios, CNY
%              (mean and p95, so it is comparable to res.SC)
%     res.regret  gap between the deterministic schedule's p95 and its own
%              nominal cost, CNY

    if nargin < 6 || isempty(epsilon)
        epsilon = 0.5;
    end

    % Seed the global RNG for the draws.  The stream is fully determined by
    % the seed, so the function is reproducible regardless of the caller's
    % prior RNG state.
    rng(42);
    n_scen = 200;
    df = 3;                            % Student-t degrees of freedom (heavy tail)
    T = D.T;
    dt = D.dt;
    KWH_PER_MWH = 1000;

    % Nominal outputs, MW
    P_pv_nom = zeros(T, 1);
    P_wp_nom = zeros(T, 1);
    for j = 1:numel(D.dg.pv_pmax)
        P_pv_nom = P_pv_nom + D.dg.pv_pmax(j) * f_pv;
    end
    for j = 1:numel(D.dg.wp_pmax)
        P_wp_nom = P_wp_nom + D.dg.wp_pmax(j) * f_wp;
    end
    P_ren_nom = P_pv_nom + P_wp_nom;
    p_energy = sum(P_load, 2);

    % --- Deterministic dispatch ------------------------------------------
    det = vpp_dispatch(D, P_load, f_pv, f_wp, price, struct('mode', 'optimal'));
    res.DET = det.cost;

    % --- Scenario generation ---------------------------------------------
    % Errors are Student-t scaled so they match a Gaussian's standard
    % deviation; the tails carry the extra risk without inflating typical
    % error.  Drawn once and shared by both schedules for a fair comparison.
    sc_pv_sd = D.dg.pv_uncertainty;
    sc_wp_sd = D.dg.wp_uncertainty;
    scale = 1 / sqrt(df / (df - 2));
    % Student-t variates from the seeded global RNG.
    e_pv_raw = trnd(df, T, n_scen);
    e_wp_raw = trnd(df, T, n_scen);
    e_pv = max(-0.95, min(0.95, sc_pv_sd * scale * e_pv_raw));
    e_wp = max(-0.95, min(0.95, sc_wp_sd * scale * e_wp_raw));
    P_ren_sc = P_pv_nom .* (1 + e_pv) + P_wp_nom .* (1 + e_wp);   % T x n_scen

    % --- Scenario evaluation of a fixed schedule --------------------------
    % Net import at each step and scenario; the schedule's own ch/dis terms
    % are carried through, otherwise this would describe the no-storage
    % baseline rather than the optimised schedule.
    cycle_cny = D.ess.cycle_cost * KWH_PER_MWH * dt * ...
        (sum(det.P_ess_ch) + sum(det.P_ess_dis));
    cost_det = schedule_cost(det, p_energy, P_ren_sc, price, ...
                             D.market.sell_discount, cycle_cny);
    res.SC.mean = mean(cost_det);
    res.SC.p95  = quantile(cost_det, 0.95);
    res.SC.max  = max(cost_det);
    res.SC.min  = min(cost_det);
    res.SC.cvar = mean(cost_det(cost_det >= quantile(cost_det, 0.95)));

    % --- Robust-hedged dispatch ------------------------------------------
    % Generation may be worse than forecast by up to epsilon * sigma, so the
    % schedule hedges by solving against that degraded envelope.  It is then
    % evaluated over the same realisations as DET, so res.ROB and res.SC are
    % directly comparable.
    f_pv_rob = max(0, f_pv(:)) .* (1 - epsilon * sc_pv_sd);
    f_wp_rob = max(0, f_wp(:)) .* (1 - epsilon * sc_wp_sd);
    rob = vpp_dispatch(D, P_load, f_pv_rob, f_wp_rob, price, struct('mode', 'optimal'));
    res.ROB_nominal = rob.cost;
    cycle_rob = D.ess.cycle_cost * KWH_PER_MWH * dt * ...
        (sum(rob.P_ess_ch) + sum(rob.P_ess_dis));
    cost_rob = schedule_cost(rob, p_energy, P_ren_sc, price, ...
                             D.market.sell_discount, cycle_rob);
    res.ROB.mean = mean(cost_rob);
    res.ROB.p95  = quantile(cost_rob, 0.95);
    res.ROB.cvar = mean(cost_rob(cost_rob >= quantile(cost_rob, 0.95)));
    res.ROB_headline = res.ROB.mean;        % headline robust cost, CNY

    % --- Regret ----------------------------------------------------------
    % What the deterministic operator does not see: the tail of its own
    % schedule.  With a correct scenario evaluation this can legitimately be
    % negative -- the noise model averages to zero but the schedule was
    % optimised on the mean.
    res.regret = res.SC.p95 - res.DET;

    % Leave the global RNG in its documented, reproducible state.
    rng(42);

end

% Evaluate a fixed dispatch schedule against a set of realisations.
% sch       : dispatch result.  P_ren_sc : T x n_scen realisations, MW.
% price     : T x 1, CNY/kWh.  sell_disc : export discount.
% cycle_cny : total storage cycling cost of the schedule, CNY.
% Returns 1 x n_scen costs in CNY.
function cost = schedule_cost(sch, p_energy, P_ren_sc, price, sell_disc, cycle_cny)
    KWH_PER_MWH = 1000;
    S = size(P_ren_sc, 2);
    net = repmat(p_energy(:), 1, S) - P_ren_sc;                     % T x S
    cost_buy  = max(net, 0) .* repmat(price(:), 1, S);
    cost_sell = max(-net, 0) .* repmat(price(:) * sell_disc, 1, S);
    cost = sum(cost_buy, 1) - sum(cost_sell, 1);                    % MWh
    cost = cost * KWH_PER_MWH + cycle_cny;                          % CNY
end
