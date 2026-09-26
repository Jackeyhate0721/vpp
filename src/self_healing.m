function res = self_healing(D, fault_bus, P_load_step)
% SELF_HEALING  Fault isolation and load restoration via tie-switching.
%
%   res = self_healing(D, fault_bus, P_load_step)
%
%   Inputs
%     D           : system data from ieee33_data()
%     fault_bus   : 1-based index of the faulted bus
%     P_load_step : n_buses x 1, load at the contingency instant, MW
%
%   The feeder is radially supplied from Bus 1.  A fault at a bus removes its
%   incident branches, splitting the network into islands; only the island
%   that contains the substation stays energised.  Restoration opens one
%   normally-open tie switch whose healthy terminal reaches an island, and
%   re-energises every bus reachable from the tie through healthy branches
%   inside that island -- including buses upstream of the tie within the
%   island, which a downstream-only search would miss.
%
%   Branch-loading feasibility is checked on the true downstream subtree of
%   every island branch in the back-fed direction, and the tie switch is
%   checked against its own rating in D.tie_cap_mva.
%
%   Outputs
%     res.isolated        : buses lost by the fault, 1-based
%     res.restored        : buses re-energised via a tie switch, 1-based
%     res.shed            : buses that remain de-energised, 1-based
%     res.tie_used        : [from, to] of the tie switch opened, 0-based, or []
%     res.isolated_load, res.restored_load, res.shed_load : MW
%     res.score           : resilience index, % of faulted load restored

    b = D.branches;
    from = b(:, 1) + 1;
    to   = b(:, 2) + 1;
    cap  = b(:, 5);                        % MVA branch capacity
    n    = D.n_buses;

    tie_cap = get_tie_cap(D);

    % --- Healthy branches: all except those incident on the faulted bus --
    healthy = ~(from == fault_bus | to == fault_bus);

    % Parent map of the healthy network: for each bus, the healthy branch that
    % feeds it from the substation side (0 if the bus is the substation or
    % has no healthy feed).
    parent = zeros(n, 1);
    parent_branch = zeros(n, 1);
    for k = 1:numel(from)
        if ~healthy(k)
            continue;
        end
        % The healthy feeder is still radial, so each non-root bus has exactly
        % one healthy incoming branch.
        if parent(to(k)) == 0
            parent(to(k)) = from(k);
            parent_branch(to(k)) = k;
        end
    end

    % --- Islands --------------------------------------------------------
    % A bus is isolated iff following healthy parent links never reaches the
    % substation.  Equivalently, it is not reachable from the substation
    % through healthy branches.
    energised = bfs_from(1, parent, to, from, healthy, n);
    isolated = find(~energised)';

    if isempty(isolated)
        res = struct();
        res.isolated = []; res.restored = []; res.shed = [];
        res.tie_used = [];
        res.isolated_load = 0; res.restored_load = 0; res.shed_load = 0;
        res.score = 100;
        return;
    end

    % --- Try each tie switch (both directions) -------------------------
    ties = D.tie_switches;                 % 0-based
    best_restored = [];
    best_tie_used = [];

    for ts = 1:size(ties, 1)
        t1 = ties(ts, 1) + 1;              % 1-based terminal A
        t2 = ties(ts, 2) + 1;              % 1-based terminal B
        ts_cap = tie_cap(ts);

        for side = 1:2
            if side == 1
                healthy_bus = t1; isolated_seed = t2;
            else
                healthy_bus = t2; isolated_seed = t1;
            end

            % A tie helps only if it connects an energised bus to an island.
            if healthy_bus == fault_bus || ~any(isolated == isolated_seed)
                continue;
            end
            if any(isolated == healthy_bus)
                continue;                  % both terminals are in an island
            end

            % Reachable set inside the island, through healthy branches only.
            reach = reach_in_island(isolated_seed, isolated, parent, to, ...
                                    from, healthy, n);

            if isempty(reach)
                continue;
            end

            % Feasibility 1: the tie itself, against its own rating.
            if sum(P_load_step(reach)) > ts_cap
                continue;
            end

            % Feasibility 2: every island branch in the back-fed direction
            % must carry its true downstream subtree load, not just one level
            % of children.
            if branch_feasible(reach, P_load_step, parent, to, from, cap, healthy)
                if sum(P_load_step(reach)) > sum(P_load_step(best_restored))
                    best_restored = reach;
                    best_tie_used = ties(ts, :);
                end
            end
        end
    end

    res.restored = best_restored;
    res.tie_used = best_tie_used;
    res.shed     = setdiff(isolated, res.restored);
    res.isolated = isolated;
    res.isolated_load = sum(P_load_step(isolated));
    res.restored_load = sum(P_load_step(res.restored));
    res.shed_load     = sum(P_load_step(res.shed));

    if res.isolated_load > 0
        res.score = 100 * res.restored_load / res.isolated_load;
    else
        res.score = 100;
    end

end

% BFS from `root` over healthy branches, returning a logical vector of the
% buses that stay energised.
function reached = bfs_from(root, parent, to, from, healthy, n)
    reached = false(n, 1);
    reached(root) = true;
    queue = root;
    steps = 0;
    while ~isempty(queue) && steps < 10 * n
        cur = queue(1);
        queue(1) = [];
        steps = steps + 1;
        % Healthy branches leaving cur in either direction.
        for k = 1:numel(from)
            if ~healthy(k)
                continue;
            end
            if from(k) == cur
                nxt = to(k);
            elseif to(k) == cur
                nxt = from(k);
            else
                continue;
            end
            if ~reached(nxt)
                reached(nxt) = true;
                queue = [queue, nxt];
            end
        end
    end
end

% Buses reachable from `start` through healthy branches, staying within
% `member` (the island).  Bidirectional, so buses upstream of `start` inside
% the island are included -- the case a downstream-only BFS misses.
function reach = reach_in_island(start, member, parent, to, from, healthy, n)
    reach = false(n, 1);
    if ~any(member == start)
        reach = [];
        return;
    end
    reach(start) = true;
    queue = start;
    steps = 0;
    while ~isempty(queue) && steps < 10 * n
        cur = queue(1);
        queue(1) = [];
        steps = steps + 1;
        for k = 1:numel(from)
            if ~healthy(k)
                continue;
            end
            if from(k) == cur
                nxt = to(k);
            elseif to(k) == cur
                nxt = from(k);
            else
                continue;
            end
            if ~reach(nxt) && any(member == nxt)
                reach(nxt) = true;
                queue = [queue, nxt];
            end
        end
    end
    reach = find(reach)';
end

% Check that every healthy branch inside the restored set carries a subtree
% load within its capacity, in the back-fed direction.
function ok = branch_feasible(reach, load, parent, to, from, cap, healthy)
    ok = true;
    reach_set = false(length(load), 1);
    reach_set(reach) = true;
    for k = 1:numel(from)
        if ~healthy(k)
            continue;
        end
        f = from(k); t = to(k);
        if ~reach_set(f) || ~reach_set(t)
            continue;
        end
        % Downstream subtree of the branch's downstream side.
        if sum(load(subtree(t, reach_set, parent))) > cap(k)
            ok = false;
            return;
        end
        % And of the upstream side, for the reversed flow direction.
        if sum(load(subtree(f, reach_set, parent))) > cap(k)
            ok = false;
            return;
        end
    end
end

% Downstream buses reachable from `start`, including `start` itself, staying
% within `member`.
function sub = subtree(start, member, parent)
    sub = false(length(member), 1);
    sub(start) = true;
    % Children of a bus are the buses whose healthy parent is it.
    queue = start;
    steps = 0;
    while ~isempty(queue) && steps < 200
        cur = queue(1);
        queue(1) = [];
        steps = steps + 1;
        kids = find(parent == cur)';
        kids = kids(member(kids));
        sub(kids) = true;
        queue = [queue, kids];
    end
    sub = find(sub)';
end

% Tie-switch rating, MVA.  Falls back to the largest branch rating if the
% data file has not been updated with explicit tie ratings.
function c = get_tie_cap(D)
    if isfield(D, 'tie_cap_mva') && ~isempty(D.tie_cap_mva)
        c = D.tie_cap_mva;
    else
        c = max(D.branches(:, 5));
    end
end
