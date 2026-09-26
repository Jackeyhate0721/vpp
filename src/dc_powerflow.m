function [theta, line_flows, v_mag] = dc_powerflow(D, P_inj, net)
% DC_POWERFLOW  Solve the linearised (DC) power flow of the IEEE 33-bus feeder.
%
%   [theta, line_flows, v_mag] = dc_powerflow(D, P_inj)
%   [theta, line_flows, v_mag] = dc_powerflow(D, P_inj, net)
%
%   Inputs
%     D     : system data from ieee33_data()
%     P_inj : n_buses x 1, net injection at every bus, MW.  Bus 1 (the
%             substation) is the slack bus; its value is ignored.
%     net   : optional, output of network_sensitivities(D).  Pass it in when
%             calling repeatedly over a horizon so the B-matrix is factored
%             once instead of 24+ times.
%
%   Outputs
%     theta      : n_buses x 1, voltage phase angles, rad
%     line_flows : n_branches x 1, active power flow per branch, MW
%     v_mag      : n_buses x 1, approximate voltage magnitudes, p.u.
%
%   All buses are 1-based in this function.  D.branches stores 0-based bus
%   numbers, so an offset of 1 is applied locally.
%
%   Branch flows are computed with the same PTDF matrix the dispatcher
%   constrains on, so the internal LP model and this solver cannot diverge.

    b = D.branches;
    r_pu = b(:, 3) / D.z_base;
    x_pu = b(:, 4) / D.z_base;
    n    = D.n_buses;

    if nargin < 3 || isempty(net)
        net = network_build(D);
    end

    from = net.from;
    to   = net.to;

    % --- Angles, slack at Bus 1 ------------------------------------------
    theta = zeros(n, 1);
    theta(2:end) = net.B_lu \ (P_inj(2:end) / D.base_mva);

    % --- Branch flows ----------------------------------------------------
    % F_k = (theta_from - theta_to) / x_k.  The angles above are per-unit
    % (P_inj / base_mva), so this ratio is already in MW -- no S_base factor.
    % Computed with the shared PTDF matrix so the dispatcher's internal model
    % and this solver cannot diverge.
    line_flows = net.A_sens * P_inj;

    % --- Approximate voltage magnitudes ----------------------------------
    % Radial network: accumulate the branch voltage drop from the slack bus
    % down.  Drop per branch is dV = (P*r + Q*x)/V with Q = P * tan(phi) from
    % the network-wide power factor, and P the active flow in per-unit.
    v_mag = ones(n, 1);
    q_factor = tan(acos(D.pf));
    parent = zeros(n, 1);
    for k = 1:numel(from)
        parent(to(k)) = from(k);
    end

    % Topological order from the root, via breadth-first search.
    visited = false(n, 1);
    visited(1) = true;
    order = zeros(n, 1);
    order(1) = 1;
    head = 1;
    tail = 1;
    while head <= tail
        cur = order(head);
        head = head + 1;
        kid_idx = find(from == cur);
        kid_idx = kid_idx(~visited(to(kid_idx)));
        if ~isempty(kid_idx)
            visited(to(kid_idx)) = true;
            tail = tail + numel(kid_idx);
            order(head:tail) = to(kid_idx)';
            head = head + numel(kid_idx);
        end
    end

    for i = 1:tail
        node = order(i);
        p = parent(node);
        if p == 0
            continue                            % slack bus, v_mag = 1.0
        end
        k = find(to == node);
        p_branch = line_flows(k) / D.base_mva;  % p.u.
        drop = p_branch * (r_pu(k) + x_pu(k) * q_factor);
        v_mag(node) = v_mag(p) - drop;
    end

end
