function net = network_build(D)
% NETWORK_BUILD  Build the DC-flow network model of the feeder once.
%
%   net = network_build(D)
%
%   Single source of truth for the branch-flow linearisation.  The dispatcher
%   and dc_powerflow both consume the same net.A_sens, so the two can never
%   disagree on sign, scale or convention.
%
%   Convention (matches dc_powerflow.m exactly):
%       theta(2:end) = B_lu \ (P_inj(2:end) / base_mva)
%       F_k = (theta(from_k) - theta(to_k)) / x_pu(k) * base_mva
%       F = A_sens * P_inj
%
%   A positive branch flow means power travelling from -> to, and a 1 MW
%   injection at any downstream bus pulls exactly 1 MW of extra import through
%   branch 1 (the substation branch), i.e. A_sens(1, 2:end) == -1.
%
%   Inputs
%     D : system data from ieee33_data()
%
%   Outputs
%     net.A_sens    : n_branches x n_buses, dF_k / dP_j [MW/MW], dimensionless
%     net.from, net.to : 1-based branch endpoints
%     net.x_pu      : branch reactances, p.u.
%     net.cap_mva   : branch capacities, MVA
%     net.B_lu      : LU of the reduced B matrix (reuse to avoid re-factorising)

    b = D.branches;
    from = b(:, 1) + 1;
    to   = b(:, 2) + 1;
    x_pu = b(:, 4) / D.z_base;

    n  = D.n_buses;
    nb = D.n_branches;

    % Bus susceptance matrix of the lossless (X-only) network.
    B = zeros(n);
    for k = 1:nb
        br = 1 / x_pu(k);
        B(from(k), from(k)) = B(from(k), from(k)) + br;
        B(to(k), to(k))     = B(to(k), to(k))     + br;
        B(from(k), to(k))   = B(from(k), to(k))   - br;
        B(to(k), from(k))   = B(to(k), from(k))   - br;
    end

    % Slack at Bus 1 (substation): eliminate row/column 1.  Store the LU
    % factorisation so callers reuse it instead of re-factorising 24+ times.
    B_red = B(2:end, 2:end);
    net.B_lu = lu(B_red);

    % ------------------------------------------------------------------
    % Sensitivity rows.  Bus 1 is the slack, so an injection there changes no
    % angle and moves no flow; by convention it is carried by theta = 0.
    % ------------------------------------------------------------------
    % PTDF row for branch k, over buses 2..n (bus 1 is the slack and stays 0):
    %   A_sens(k, 2:n) = (B_inv(fi-1, :) - B_inv(ti-1, :)) / x_k
    % with a missing term dropped when the branch endpoint is the slack bus.
    %
    % Derivation: with the reduced susceptance matrix built from 1/x_pu,
    % theta_red = B_inv * (P_inj / base_mva), so
    %   F_k = (theta_from - theta_to) / x_k = ((B_inv(fi-1,:) - B_inv(ti-1,:))
    %          / x_k) * (P_inj_reduced / base_mva) * base_mva
    % = A_sens(k,:) * P_inj_mw.  The 1/x_pu of the susceptance matrix and the
    % /x_pu division above combine to give the dimensionless MW/MW ratio.
    %
    % Sign convention: from - to, so a 1 MW injection downstream draws 1 MW
    % extra import through the substation branch (A_sens(1, 2:end) == -1).
    net.A_sens = zeros(nb, n);
    % B_inv_rows = inv(B_red).  Its rows are indexed 1..n-1 and correspond to
    % buses 2..n, so bus j (j >= 2) is row j-1.  `from`/`to` are already
    % 1-based, so a bus index is used directly as the row index.
    B_inv_rows = inv(B_red);
    for k = 1:nb
        fi = from(k);
        ti = to(k);
        row = zeros(1, n - 1);
        if fi > 1
            row = row + B_inv_rows(fi - 1, :);
        end
        if ti > 1
            row = row - B_inv_rows(ti - 1, :);
        end
        net.A_sens(k, 2:n) = row / x_pu(k);        % MW per MW, dimensionless
    end

    net.from    = from;
    net.to      = to;
    net.x_pu    = x_pu;
    net.cap_mva = b(:, 5);

    % ------------------------------------------------------------------
    % Sanity checks on the sensitivity matrix itself.  These must always hold
    % for a radial feeder; a failure here means the matrix is wrong (wrong
    % sign, wrong scale, dropped term) rather than the data.
    % ------------------------------------------------------------------
    if ~all(abs(net.A_sens) <= 1 + 1e-9)
        error('network_build:range', ...
            'Every PTDF entry of a radial feeder must lie in [-1, 1]; got max |A_sens| = %.3g', ...
            max(abs(net.A_sens(:))));
    end

    if max(abs(net.A_sens(1, 2:end) + 1)) >= 1e-9
        error('network_build:substation', ...
            ['A 1 MW injection anywhere downstream must draw exactly 1 MW extra import ' ...
             'through the substation branch; got %s'], ...
            mat2str(net.A_sens(1, 2:end), 4));
    end

    if abs(net.A_sens(1, 1)) >= 1e-12
        error('network_build:slack', ...
            'Injection at the slack bus must not change any branch flow.');
    end

end
