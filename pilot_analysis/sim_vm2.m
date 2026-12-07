function out = sim_vm2(cfg)
% Ablation version: cfg.part_mass in {'current','initial','nominal'},
% cfg.target_mass in {'current','fixed'}, cfg.capacity (logical): payload-capacitated assignment.
% Fast, faithful re-implementation of the event loop in
% TestCode6/CoordinateNodes_Edge_Limited_Energy_Limit_Mass_2.m
% with a switch for what the PLANNER believes about mass:
%   'evolving' : current mass (the paper's method)
%   'static'   : initial mass, frozen (static heterogeneity, Davoodi-2020 style)
%   'homog'    : one nominal mass for all agents (plain hop-distance Voronoi)
% Physics (travel time, energy, payload) always uses the TRUE current mass.
paras = cfg.paras;
D = cfg.D; succ = cfg.succ;
nn = size(D,1);
den = cfg.den(:);
nr = numel(cfg.M0);
r = cfg.r_init(:)';
M = cfg.M0(:)'; Mmin = cfg.M_min(:)'; E = cfg.E0(:)';
status = 3*ones(1,nr);           % 1 moving, 2 serving, 3 unassigned
tq = zeros(1,nr);
target = r;
t_done = NaN;
Emin = E;
nrep = 0;
hist_t = 0; hist_M = M; hist_E = E; hist_den = sum(den);
for iter = 1:cfg.max_iter
    [tnow, i] = min(tq);
    active = (status == 1 | status == 3);
    switch cfg.part_mass
        case 'current', Mp = M;
        case 'initial', Mp = cfg.M0(:)';
        case 'nominal', Mp = mean(cfg.M0)*ones(1,nr);
    end
    tb = zeros(1,nr); ecb = zeros(1,nr);
    for j = 1:nr, s = blk(Mp(j), paras); tb(j) = s.te; ecb(j) = s.ec; end
    estep = floor(E./ecb);
    tbp = tb; tbp(~active) = 1000;
    liq = (M - Mmin) > 0.01;
    C = zeros(nn, nr);
    for j = 1:nr
        dj = D(r(j),:)';
        reach = dj <= estep(j);
        C(:,j) = tbp(j)*dj.*reach + (~reach)*100 + (~liq(j))*100;
    end
    [~, f] = min([100*ones(nn,1) C], [], 2);
    V = f - 1;
    if cfg.capacity
        % payload-capacitated assignment of demand nodes: nearest-in-time first,
        % an agent takes a node only while its remaining liquid covers it
        dn = find(den > 0);
        V(dn) = 0;
        capl = max(M - Mmin, 0);
        [cs, idx] = sort(reshape(C(dn,:), [], 1));
        [qq, jj] = ind2sub([numel(dn) nr], idx);
        for t = 1:numel(idx)
            if cs(t) >= 100, break; end
            q = dn(qq(t)); j = jj(t);
            if V(q) == 0 && capl(j) >= paras.alpha*den(q) - 1e-12
                V(q) = j; capl(j) = capl(j) - paras.alpha*den(q);
            end
        end
        % leftovers (capacity exhausted): nearest agent that still has liquid
        left = dn(V(dn) == 0);
        for q = left'
            [cmin, j] = min(C(q,:));
            if cmin < 100, V(q) = j; end
        end
    end
    nrep = nrep + 1;
    % next best target for every agent (mass-aware one-step lookahead)
    for j = 1:nr
        nodes = find(den > 0 & V == j);
        if isempty(nodes)
            target(j) = r(j);
        elseif numel(nodes) == 1
            target(j) = nodes;
        else
            Ha = zeros(numel(nodes),1);
            for q = 1:numel(nodes)
                if strcmp(cfg.target_mass, 'current')
                    Mnew = remW(M(j), Mmin(j), den(nodes(q)), paras);
                    tbn = blk(Mnew, paras).te;
                else
                    tbn = tb(j);
                end
                Ha(q) = tbn * (D(nodes(q), nodes) * den(nodes));
            end
            [~, kmin] = min(Ha);
            target(j) = nodes(kmin);
        end
    end
    % next hop for the triggering agent
    if target(i) == r(i)
        nxt = r(i);
    else
        s = succ{r(i)};
        s = s(D(s, target(i)) == D(r(i), target(i)) - 1);
        nxt = s(1);
    end
    sb = blk(M(i), paras);
    if nxt == target(i) && status(i) == 2
        tq(i) = tnow + paras.task_time_cost;
    else
        tq(i) = tnow + sb.te;
    end
    % act
    if status(i) == 1 || status(i) == 3
        if r(i) ~= nxt
            status(i) = 1; r(i) = nxt; E(i) = E(i) - sb.ec;
        else
            E(i) = E(i) - paras.c0*M(i)*sb.te;   % hover
        end
        if r(i) == target(i), status(i) = 2; end   % as in original (idle agents also enter 2)
    elseif status(i) == 2
        status(i) = 1;
        old = M(i);
        M(i) = remW(old, Mmin(i), den(r(i)), paras);
        den(r(i)) = remDen(old, Mmin(i), den(r(i)), paras);
        E(i) = E(i) - paras.c0*(old + M(i))/2*paras.task_time_cost;
    end
    Emin = min(Emin, E);
    hist_t(end+1) = tnow; hist_M(end+1,:) = M; hist_E(end+1,:) = E; hist_den(end+1) = sum(den); %#ok<AGROW>
    if sum(den) <= 1e-9 && isnan(t_done)
        t_done = tnow + paras.task_time_cost;
        break
    end
end
out.t_done = t_done;
out.residual = sum(den);
out.E_used = sum(cfg.E0(:)' - E);
out.Emin = Emin;
out.n_violate = sum(Emin < 0);
out.M_final = M;
out.E_final = E;
out.iters = iter;
out.hist_t = hist_t; out.hist_M = hist_M; out.hist_E = hist_E; out.hist_den = hist_den;
end

function m2 = remW(m, mmin, den, paras)
ml = m - mmin; mc = den*paras.alpha;
if ml > mc, m2 = m - mc; else, m2 = mmin; end
end

function d2 = remDen(m, mmin, den, paras)
dmax = (m - mmin)/paras.alpha;
if dmax > den, d2 = 0; else, d2 = den - dmax; end
end
