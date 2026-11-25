function [path, cost, nExpanded, closed] = astarGrid(costCube, startIdx, goalIdx, hVec, dirs, wH, wG)
% ASTARGRID  A* shortest path on an 8-connected grid with DIRECTED edge costs.
%
%   [path, cost, nExpanded, closed] = astarGrid(costCube, startIdx, goalIdx, hVec, dirs, wH, wG)
%
%   costCube(r,c,k) : cost of moving from cell (r,c) in direction k (Inf = blocked)
%   startIdx, goalIdx: linear indices of the start and goal cells
%   hVec(n)         : heuristic = lower bound on the remaining cost from node n
%                     (use zeros(N,1) to get Dijkstra's algorithm)
%   dirs            : 8x2 [d_row d_col] direction offsets
%
%   path      : linear indices from start to goal ([] if unreachable)
%   cost      : total cost of the path
%   nExpanded : number of nodes expanded (a measure of search effort)
%   closed    : N x 1 logical, true for every expanded node (for plotting)
%
%   Optional weights on the priority key  f = wG*g + wH*h  (defaults wH = 1, wG = 1):
%     wG = 1, wH = 1  -> A*                 optimal if h never overestimates
%     wG = 1, wH = 0  -> Dijkstra           (uniform-cost search, uninformed)
%     wG = 1, wH > 1  -> weighted A*        cost <= wH x optimal, fewer expansions
%     wG = 0, wH = 1  -> greedy best-first  fastest, no optimality guarantee
%   Expanded nodes are never reopened, which keeps the weighted-A* bound
%   because our heuristics are consistent (h(u) <= cost(u,v) + h(v)).
%
% Uses a binary min-heap written inline: MATLAB has no built-in priority queue,
% and calling a helper per push/pop would copy the heap arrays every time.

    if nargin < 6 || isempty(wH), wH = 1; end
    if nargin < 7 || isempty(wG), wG = 1; end

    [nR, nC, nD] = size(costCube);
    N       = nR * nC;
    costLin = reshape(costCube, N, nD);
    offs    = dirs(:,1) + dirs(:,2) * nR;      % linear-index offset per direction

    g      = inf(N, 1);  g(startIdx) = 0;      % best known cost from start
    parent = zeros(N, 1);
    closed = false(N, 1);

    cap = 8*N + 16;                            % lazy deletion -> allow duplicates
    hk  = zeros(cap, 1);  hn = zeros(cap, 1);  hs = 1;
    hk(1) = wH * hVec(startIdx);  hn(1) = startIdx;
    nExpanded = 0;

    while hs > 0
        % ---- pop node with smallest f = g + h ----
        u = hn(1);
        hk(1) = hk(hs);  hn(1) = hn(hs);  hs = hs - 1;
        i = 1;
        while true                             % sift down
            l = 2*i;
            if l > hs, break; end
            m = l;
            if l + 1 <= hs && hk(l+1) < hk(l), m = l + 1; end
            if hk(m) < hk(i)
                tk = hk(i); hk(i) = hk(m); hk(m) = tk;
                tn = hn(i); hn(i) = hn(m); hn(m) = tn;
                i = m;
            else
                break
            end
        end

        if closed(u), continue; end            % stale duplicate
        closed(u) = true;
        nExpanded = nExpanded + 1;
        if u == goalIdx, break; end

        % ---- relax the 8 outgoing moves ----
        ru = mod(u - 1, nR) + 1;
        cu = floor((u - 1) / nR) + 1;
        for k = 1:nD
            rv = ru + dirs(k,1);  cv = cu + dirs(k,2);
            if rv < 1 || rv > nR || cv < 1 || cv > nC, continue; end
            v = u + offs(k);
            if closed(v), continue; end
            w = costLin(u, k);
            if ~isfinite(w), continue; end
            gv = g(u) + w;
            if gv < g(v)
                g(v) = gv;  parent(v) = u;
                hs = hs + 1;  hk(hs) = wG*gv + wH*hVec(v);  hn(hs) = v;
                i = hs;
                while i > 1                    % sift up
                    pI = floor(i/2);
                    if hk(pI) > hk(i)
                        tk = hk(i); hk(i) = hk(pI); hk(pI) = tk;
                        tn = hn(i); hn(i) = hn(pI); hn(pI) = tn;
                        i = pI;
                    else
                        break
                    end
                end
            end
        end
    end

    cost = g(goalIdx);
    if ~isfinite(cost), path = []; return; end
    path = goalIdx;
    while path(1) ~= startIdx
        path = [parent(path(1)); path]; %#ok<AGROW>
    end
end
