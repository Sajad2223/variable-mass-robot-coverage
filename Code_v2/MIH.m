classdef MIH
%MIH  Coverage control over graphs with mission-induced heterogeneity.
%   Library used by main_mih.m. Every function is a static method, called
%   as MIH.<name>(...). Sections:
%     1. graph            grid, hop
%     2. agent dynamics   edge, speedProfile
%     3. scenarios        paperDemand, makeAgents, mission, randomScenario
%     4. simulation       simulate, commit
%     5. assignment       assign, pickCommit, selectTarget
%     6. experiments      expModel, expCase, expMonteCarlo, expDemand,
%                         expScaling, expMismatch
%     7. plotting         fig*, style helpers

methods (Static)

%% ======================= 1. graph ================================
function G = grid(nx, ny, kind)
% Directed grid with unit edge length. kind = 'oneway' is the checkerboard
% one-way grid of the paper (cells with x+y even emit horizontally, the
% others vertically); kind = 'twoway' adds both directions everywhere.
n = nx*ny;
[X, Y] = ndgrid(1:nx, 1:ny);                 % node k = (y-1)*nx + x
x = X(:); y = Y(:); k = (1:n)';
ev = mod(x + y, 2) == 0;
if strcmp(kind, 'twoway'), hz = true(n,1); vt = true(n,1); else, hz = ev; vt = ~ev; end
s = [k(hz & x>1);   k(hz & x<nx);   k(vt & y>1);    k(vt & y<ny)];
t = [k(hz & x>1)-1; k(hz & x<nx)+1; k(vt & y>1)-nx; k(vt & y<ny)+nx];
G.dg = digraph(s, t, ones(numel(s),1), n);
assert(max(conncomp(G.dg)) == 1, 'MIH:graph', 'graph is not strongly connected');
G.pos = [x y]; G.n = n; G.nx = nx; G.ny = ny; G.len = 1;
G.rows = containers.Map('KeyType','double','ValueType','any');
if n <= 2500, G.H = distances(G.dg, 'Method','unweighted'); else, G.H = []; end
end

function R = hop(G, src, dst)
% Hop distances from vertices src to vertices dst (numel(src) x numel(dst)).
if ~isempty(G.H), R = G.H(src, dst); return; end
R = zeros(numel(src), numel(dst));
for a = 1:numel(src)
    s = src(a);
    if ~isKey(G.rows, s), G.rows(s) = distances(G.dg, s, 'Method','unweighted'); end
    row = G.rows(s);
    R(a,:) = row(dst);
end
end

%% =================== 2. agent dynamics ===========================
function [te, ec, vm, td] = edge(d, M, p)
% Minimum rest-to-rest time te over an edge of length d for total mass M
% (full horizontal thrust, then full braking), energy ec = M (c0 te + c1 d),
% peak speed vm and switching time td. Uses the closed form
%   a d = ln cosh(u) + 0.5 ln(1 + tanh(u)^2),  te = (u + atan(tanh u))/w.
persistent cache
if isempty(cache), cache = containers.Map('KeyType','char','ValueType','any'); end
key = sprintf('%.9g|%.12g|%.9g|%.9g|%.9g|%.9g', d, M, p.A, p.Tp, p.c0, p.c1);
if isKey(cache, key)
    v = cache(key); te = v(1); ec = v(2); vm = v(3); td = v(4); return
end
F = p.Tp^2 - (M*p.g)^2;
if F <= 0, error('MIH:thrust', 'thrust-to-weight ratio <= 1 (M = %g kg)', M); end
F = sqrt(F);                                  % max horizontal thrust
a = p.A/M; b = F/M; k = sqrt(b/a); w = sqrt(a*b);
phi = @(u) u + log1p(exp(-2*u)) - log(2) + 0.5*log1p(tanh(u).^2) - a*d;
hi = 1; while phi(hi) < 0, hi = 2*hi; end
u = fzero(phi, [0 hi]);
td = u/w; vm = k*tanh(u);
te = (u + atan(tanh(u)))/w;
ec = M*(p.c0*te + p.c1*d);
cache(key) = [te ec vm td];
end

function v = speedProfile(t, d, M, p)
% Speed at local times t in [0, te] while traversing one edge.
[te, ~, ~, td] = MIH.edge(d, M, p);
F = sqrt(p.Tp^2 - (M*p.g)^2); a = p.A/M; b = F/M; k = sqrt(b/a); w = sqrt(a*b);
v = zeros(size(t));
i1 = t <= td;            v(i1) = k*tanh(w*t(i1));
i2 = t > td & t <= te;   v(i2) = k*tan(w*(te - t(i2)));
end

%% ======================= 3. scenarios ============================
function sigma = paperDemand(G)
% The 24-vertex demand map of the illustrative scenario: [x y sigma].
D = [3 1 10; 13 1 10; 1 2 40; 11 2 40; 3 3 80; 13 3 80; 5 4 10; 15 4 10;
     6 7 10; 16 7 10; 1 9 10; 11 9 10; 3 11 10; 13 11 10; 1 12 40; 11 12 40;
     3 13 80; 13 13 80; 5 14 10; 15 14 10; 6 17 10; 16 17 10; 1 19 10; 11 19 10];
sigma = zeros(G.n, 1);
sigma((D(:,2)-1)*G.nx + D(:,1)) = D(:,3);
end

function ag = makeAgents(base, starts, ell0, E0, Tp, A)
% Agent struct array from a nominal agent and per-agent overrides.
N = numel(starts);
for i = N:-1:1
    ag(i) = base;
    ag(i).start = starts(i); ag(i).ell0 = ell0(i); ag(i).E0 = E0(i);
    if nargin > 4 && ~isempty(Tp), ag(i).Tp = Tp(i); end
    if nargin > 5 && ~isempty(A),  ag(i).A  = A(i);  end
end
end

function sc = mission(cfg, sigma)
sc.sigma0 = sigma(:); sc.alpha = cfg.alpha; sc.ts = cfg.ts;
sc.Eres = cfg.Eres; sc.eta = cfg.eta; sc.kappa = cfg.kappa;
end

function [ag, sc] = randomScenario(G, cfg, N, h, rho, seed)
% Random demand and a team whose payload, thrust, drag and battery are
% spread by the heterogeneity strength h around the nominal agent.
% Demand is scaled so that alpha*sum(sigma) = rho * team payload.
rs = RandStream('mt19937ar', 'Seed', seed);
mc = cfg.mc;
K = min(mc.tasksPerAgent*N, mc.maxTasks);
K = min(K, G.n - N);
nodes = randperm(rs, G.n, K);
starts = randperm(rs, G.n, N);
u = 2*rand(rs, 4, N) - 1;
ell0 = mc.ell0 * (1 + h*u(1,:));
Tp = cfg.agent.Tp * (1 + mc.paramSpread*h*u(2,:));
A  = cfg.agent.A  * (1 + mc.paramSpread*h*u(3,:));
E0 = mc.E0 * (1 + mc.energySpread*h*u(4,:));
w = mc.sigmaRange(1) + (mc.sigmaRange(2) - mc.sigmaRange(1))*rand(rs, K, 1);
sigma = zeros(G.n, 1);
sigma(nodes) = w * (rho*sum(ell0)/cfg.alpha) / sum(w);
ag = MIH.makeAgents(cfg.agent, starts, ell0, E0, Tp, A);
sc = MIH.mission(cfg, sigma);
end

%% ======================= 4. simulation ===========================
function R = simulate(G, ag, sc, m, opts)
% Event-triggered deployment with target commitment and demand
% reservation (Algorithm 1). m = method struct with fields
%   assign: 'lp' (capacity-aware) | 'voronoi' (binary payload constraint)
%   mass:   'current' | 'initial' | 'nominal'  (mass used in the metric)
%   target: 'lookahead' | 'nearest' | 'paper'
% opts.tSnap: also return the states at the first epochs with t >= tSnap(k).
if nargin < 5, opts = struct(); end
if ~isfield(opts, 'tSnap'), opts.tSnap = []; end
N = numel(ag); al = sc.alpha;
S.sigma = sc.sigma0(:); S.resv = zeros(G.n, 1);
S.pos = [ag.start]; S.ell = [ag.ell0]; S.E = [ag.E0];
S.busy = false(1,N); S.alive = true(1,N);
S.tgt = S.pos; S.dlv = zeros(1,N); S.tfree = zeros(1,N);
S.Eplan = zeros(1,N); S.Etrue = zeros(1,N); S.crash = inf(1,N);
lpopt = optimoptions('linprog', 'Display', 'none');
trips = struct('i',{},'v',{},'path',{},'t0',{},'ta',{},'tf',{},'M0',{},'M1',{}, ...
               'E0',{},'E1',{},'E2',{},'dlv',{},'crashed',{});
lastTrip = zeros(1,N);
curve = [0 sum(S.sigma)];
st.nplan = 0; st.tplan = 0; st.shared = []; st.bound = []; st.ncrash = 0;
snap = {};
t = 0;
while true
    while numel(snap) < numel(opts.tSnap) && t >= opts.tSnap(numel(snap) + 1)
        snap{end+1} = S; snap{end}.t = t; %#ok<AGROW>
    end
    % ---- planning epoch: commit idle agents one at a time ----
    while any(~S.busy & S.alive)
        c0 = tic;
        P = MIH.assign(G, ag, sc, m, S, t, lpopt);
        [i, v] = MIH.pickCommit(G, ag, sc, m, S, P);
        st.tplan = st.tplan + toc(c0); st.nplan = st.nplan + 1;
        if P.isLP && P.nelig > 0
            st.shared(end+1) = P.nshared; st.bound(end+1) = P.nelig - 1;
        end
        if i == 0, break; end
        [S, trip] = MIH.commit(G, ag, sc, S, i, v, t);
        trips(end+1) = trip; lastTrip(i) = numel(trips); %#ok<AGROW>
    end
    if ~any(S.busy), break; end
    % ---- next event: service completion or (with model mismatch) crash ----
    bj = find(S.busy);
    [t, k] = min(min(S.tfree(bj), S.crash(bj)));
    j = bj(k); v = S.tgt(j);
    S.busy(j) = false;
    if S.crash(j) < S.tfree(j)
        S.alive(j) = false; S.E(j) = 0; S.ell(j) = 0;
        S.resv(v) = max(S.resv(v) - S.dlv(j)/al, 0);
        trips(lastTrip(j)).crashed = true;
        st.ncrash = st.ncrash + 1;
    else
        S.pos(j) = v; S.ell(j) = max(S.ell(j) - S.dlv(j), 0); S.E(j) = S.E(j) - S.Etrue(j);
        S.sigma(v) = S.sigma(v) - S.dlv(j)/al; S.resv(v) = S.resv(v) - S.dlv(j)/al;
        if S.sigma(v) < 1e-9, S.sigma(v) = 0; end
        if S.resv(v) < 1e-9, S.resv(v) = 0; end
    end
    curve(end+1,:) = [t sum(S.sigma)]; %#ok<AGROW>
end
tot0 = sum(sc.sigma0);
R.complete = sum(S.sigma) <= 1e-6*tot0;
R.makespan = curve(end,1);
R.served = 1 - sum(S.sigma)/tot0;
R.auc = sum(curve(1:end-1,2) .* diff(curve(:,1)));
R.Eused = sum([ag.E0] - S.E);
R.Emin = min(S.E(S.alive)); if isempty(R.Emin), R.Emin = 0; end
R.ncrash = st.ncrash;
R.ntrips = numel(trips);
R.tplan = st.tplan / max(st.nplan, 1);
R.nplan = st.nplan;
R.shared = st.shared; R.bound = st.bound;
R.curve = curve; R.trips = trips; R.final = S; R.snap = snap;
end

function [S, trip] = commit(G, ag, sc, S, i, v, t)
% Agent i commits to target v: deliver min(payload, unreserved need),
% follow a shortest path, reserve the delivery at v.
a = ag(i); al = sc.alpha;
need = max(S.sigma(v) - S.resv(v), 0);
d = min(S.ell(i), al*need);
M0 = a.mb + S.ell(i); M1 = M0 - d;
path = shortestpath(G.dg, S.pos(i), v, 'Method', 'unweighted');
h = numel(path) - 1;
[te, ec] = MIH.edge(G.len, M0, a);
Etrav = h*ec;
Eserv = a.c0*(M0 + M1)/2*sc.ts;               % mass falls linearly while spraying
kf = 1 + sc.eta;                              % true / model power ratio
ta = t + h*te; tf = ta + sc.ts;
crash = inf;
if kf*(Etrav + Eserv) > S.E(i)
    if kf*Etrav >= S.E(i)
        crash = t + S.E(i)/(kf*ec)*te;
    else
        crash = ta + (S.E(i) - kf*Etrav)/(kf*a.c0*(M0 + M1)/2);
    end
end
S.busy(i) = true; S.tgt(i) = v; S.dlv(i) = d; S.tfree(i) = tf;
S.Eplan(i) = Etrav + Eserv; S.Etrue(i) = kf*(Etrav + Eserv); S.crash(i) = crash;
S.resv(v) = S.resv(v) + d/al;
trip = struct('i',i,'v',v,'path',path,'t0',t,'ta',ta,'tf',tf,'M0',M0,'M1',M1, ...
              'E0',S.E(i),'E1',S.E(i)-kf*Etrav,'E2',S.E(i)-kf*(Etrav+Eserv), ...
              'dlv',d,'crashed',false);
end

%% ======================= 5. assignment ===========================
function P = assign(G, ag, sc, m, S, t, lpopt)
% Partition the unreserved demand among agents at time t using projected
% (post-commitment) agent states. Returns shares Y (kg of payload per
% agent and task vertex), the planner cost C and energy feasibility F.
N = numel(ag); al = sc.alpha;
sh = max(S.sigma - S.resv, 0);
T = find(sh > 1e-9)'; nT = numel(T);
b = S.busy;
pp = S.pos; lp = S.ell; Ep = S.E; tp = t*ones(1,N);
pp(b) = S.tgt(b); lp(b) = S.ell(b) - S.dlv(b); Ep(b) = S.E(b) - sc.kappa*S.Eplan(b); tp(b) = S.tfree(b);
lp = max(lp, 0);
elig = S.alive & lp > 1e-9;
Mp = [ag.mb] + lp;
tau = zeros(1,N);
for i = 1:N
    switch m.mass
        case 'current', tau(i) = MIH.edge(G.len, Mp(i), ag(i));
        case 'initial', tau(i) = MIH.edge(G.len, ag(i).mb + ag(i).ell0, ag(i));
        case 'nominal', tau(i) = 1;           % hop-count metric
    end
end
P.T = T; P.isLP = strcmp(m.assign, 'lp'); P.nshared = 0; P.nelig = 0;
P.Y = zeros(N, nT); P.C = zeros(N, nT); P.F = false(N, nT);
P.tau = tau; P.Mp = Mp; P.lp = lp; P.sh = sh; P.pp = pp; P.elig = elig;
if nT == 0 || ~any(elig), return; end
Hh = MIH.hop(G, pp, T);
C = (tp' - t) + tau' .* Hh;
F = false(N, nT);
for i = find(elig)
    [~, ec] = MIH.edge(G.len, Mp(i), ag(i));
    F(i,:) = Ep(i) >= sc.kappa*(ec*Hh(i,:) + ag(i).c0*Mp(i)*sc.ts) + sc.Eres;
end
P.C = C; P.F = F;
Y = zeros(N, nT);
if ~P.isLP
    % time-Voronoi with binary payload/energy constraints
    Cm = C; Cm(~F) = inf;
    [cmin, own] = min(Cm, [], 1);
    q = find(isfinite(cmin));
    Y(sub2ind([N nT], own(q), q)) = al*sh(T(q));
else
    % capacity-aware partition: transportation LP with unserved slack u
    [ii, qq] = find(F);
    nv = numel(ii);
    if nv > 0
        c = C(sub2ind([N nT], ii, qq));
        Gam = 1 + N*max(c);                     % > N max c: maximal service first
        f = [c; Gam*ones(nT,1)];
        Aeq = [sparse(qq, (1:nv)', 1, nT, nv), speye(nT)];
        beq = al*sh(T)';
        rowsA = unique(ii);
        [~, ri] = ismember(ii, rowsA);
        Ain = [sparse(ri, (1:nv)', 1, numel(rowsA), nv), sparse(numel(rowsA), nT)];
        bin = lp(rowsA)';
        x = linprog(f, Ain, bin, Aeq, beq, zeros(nv+nT,1), [], lpopt);
        if isempty(x), error('MIH:lp', 'linprog failed'); end
        y = x(1:nv); y(y < 1e-10) = 0;
        Y(sub2ind([N nT], ii, qq)) = y;
        P.nshared = sum(sum(Y > 1e-9, 1) >= 2);
        P.nelig = numel(rowsA);
    end
end
P.Y = Y;
end

function [ibest, vbest] = pickCommit(G, ag, sc, m, S, P)
% Among idle agents with a non-empty share, the one whose selected target
% is reached soonest commits first (ties: lowest index).
ibest = 0; vbest = 0; best = inf;
for i = find(~S.busy & S.alive)
    q = find(P.Y(i,:) > 1e-9);
    if isempty(q), continue; end
    qs = MIH.selectTarget(G, ag(i), sc, m, P, i, q);
    if P.C(i,qs) < best, best = P.C(i,qs); ibest = i; vbest = P.T(qs); end
end
end

function qs = selectTarget(G, a, sc, m, P, i, q)
% Next target within agent i's share q (indices into P.T).
%   nearest:   soonest reachable task
%   lookahead: latency of the share if v is served first, using the mass
%              after serving v (mass-aware one-step lookahead)
%   paper:     post-service coverage cost only (rule of the earlier version)
if numel(q) == 1 || strcmp(m.target, 'nearest')
    [~, k] = min(P.C(i,q)); qs = q(k); return
end
s = P.Y(i,q)/sc.alpha;                        % demand units served by i
v = P.T(q);
Hqq = MIH.hop(G, v, v);
J = zeros(1, numel(q));
for k = 1:numel(q)
    if strcmp(m.mass, 'current')
        Mplus = P.Mp(i) - min(P.lp(i), sc.alpha*P.sh(v(k)));
        tauPlus = MIH.edge(G.len, Mplus, a);
    else
        tauPlus = P.tau(i);
    end
    others = true(1, numel(q)); others(k) = false;
    post = tauPlus * (Hqq(k, others) * s(others)');
    if strcmp(m.target, 'lookahead')
        J(k) = P.C(i,q(k))*sum(s) + post;
    else
        J(k) = post;
    end
end
[~, k] = min(J); qs = q(k);
end

%% ======================= 6. experiments ==========================
function out = expModel(cfg)
% Edge time, energy and speed profiles versus mass (Lemma 1).
p = cfg.agent;
out.M = linspace(p.mb, 1.9, 60);
out.te = arrayfun(@(M) MIH.edge(1, M, p), out.M);
[~, ec] = arrayfun(@(M) MIH.edge(1, M, p), out.M);
out.ec = ec;
out.Mprof = cfg.model.Mprofiles;
out.prof = cell(size(out.Mprof));
for k = 1:numel(out.Mprof)
    te = MIH.edge(1, out.Mprof(k), p);
    tt = linspace(0, te, 200);
    out.prof{k} = [tt; MIH.speedProfile(tt, 1, out.Mprof(k), p)];
end
end

function out = expCase(cfg)
% Illustrative scenario: all methods on the same team and demand map.
c = cfg.case;
G = MIH.grid(c.grid(1), c.grid(2), c.graph);
ag = MIH.makeAgents(cfg.agent, c.starts, c.ell0, c.E0, c.Tp, c.A);
sc = MIH.mission(cfg, MIH.paperDemand(G));
out.G = G; out.ag = ag; out.sc = sc; out.methods = cfg.methods;
for k = 1:numel(cfg.methods)
    opts = struct();
    if k == 1, opts.tSnap = c.tSnap; end
    out.R{k} = MIH.simulate(G, ag, sc, cfg.methods(k), opts);
end
% the same state partitioned by the speed-only rule and by the LP; among
% the candidate snapshots, show the one where the speed-only partition
% overloads agents the most (largest load in excess of payload)
lpopt = optimoptions('linprog', 'Display', 'none');
best = -inf;
for s = 1:numel(out.R{1}.snap)
    snap = out.R{1}.snap{s};
    P1 = MIH.assign(G, ag, sc, cfg.methods(c.speedOnlyIdx), snap, snap.t, lpopt);
    excess = sum(max(sum(P1.Y, 2)' - P1.lp, 0));
    if excess > best
        best = excess;
        out.snap = snap; out.Psnap{1} = P1;
        out.Psnap{2} = MIH.assign(G, ag, sc, cfg.methods(1), snap, snap.t, lpopt);
    end
end
out.excess = best;
% identical team: heterogeneity emerges from the mission alone
agI = MIH.makeAgents(cfg.agent, c.starts, c.ell0(1)*ones(1,6), c.E0(1)*ones(1,6), [], []);
out.agI = agI;
out.RI = MIH.simulate(G, agI, sc, cfg.methods(1));
end

function out = expMonteCarlo(cfg, Ns, hs, rho, methods, seeds)
% Paired comparison of methods over random scenarios.
G = MIH.grid(cfg.mc.grid(1), cfg.mc.grid(2), cfg.mc.graph);
nm = numel(methods); ns = numel(seeds);
out.N = Ns; out.h = hs; out.rho = rho; out.methods = methods;
out.makespan = nan(numel(Ns), numel(hs), numel(rho), ns, nm);
out.auc = out.makespan; out.served = out.makespan; out.tplan = out.makespan;
out.shared = out.makespan; out.bound = out.makespan; out.ncrash = out.makespan;
out.Eused = out.makespan; out.ntrips = out.makespan; out.tripBound = out.makespan;
out.Emin = out.makespan; out.Eres = out.makespan;
for a = 1:numel(Ns)
  for b = 1:numel(hs)
    for r = 1:numel(rho)
      ms = nan(ns, nm); au = ms; sv = ms; tp = ms; sh = ms; bd = ms; nc = ms; eu = ms;
      nt = ms; tb = ms; em = ms; er = ms;
      N = Ns(a); h = hs(b); rr = rho(r);
      parfor s = 1:ns
          [ag, sc] = MIH.randomScenario(G, cfg, N, h, rr, seeds(s));
          for k = 1:nm
              R = MIH.simulate(G, ag, sc, methods(k));
              ms(s,k) = R.makespan; au(s,k) = R.auc; sv(s,k) = R.served;
              tp(s,k) = R.tplan; nc(s,k) = R.ncrash; eu(s,k) = R.Eused;
              if ~isempty(R.shared), sh(s,k) = max(R.shared - R.bound); bd(s,k) = numel(R.shared); end
              nt(s,k) = R.ntrips; tb(s,k) = nnz(sc.sigma0) + N;     % Theorem 2 bound
              em(s,k) = R.Emin; er(s,k) = sc.Eres;                  % Theorem 3
          end
      end
      out.makespan(a,b,r,:,:) = ms; out.auc(a,b,r,:,:) = au; out.served(a,b,r,:,:) = sv;
      out.tplan(a,b,r,:,:) = tp; out.shared(a,b,r,:,:) = sh; out.bound(a,b,r,:,:) = bd;
      out.ncrash(a,b,r,:,:) = nc; out.Eused(a,b,r,:,:) = eu;
      out.ntrips(a,b,r,:,:) = nt; out.tripBound(a,b,r,:,:) = tb;
      out.Emin(a,b,r,:,:) = em; out.Eres(a,b,r,:,:) = er;
      fprintf('  MC N=%d h=%.1f rho=%.2f done\n', N, h, rr);
    end
  end
end
end

function out = expPayload(cfg)
% Value of mass tracking versus payload size (payload fraction of take-off mass).
p = cfg.payload;
out.ell0 = p.ell0; out.frac = p.ell0 ./ (p.ell0 + cfg.agent.mb);
out.mc = cell(1, numel(p.ell0));
for a = 1:numel(p.ell0)
    c2 = cfg; c2.mc.ell0 = p.ell0(a);
    out.mc{a} = MIH.expMonteCarlo(c2, p.N, p.h, cfg.mc.rho, cfg.methods(cfg.mcShow), 1:p.seeds);
end
end

function v = verifyTheory(varargin)
% Aggregate checks of Theorem 1(b), Theorem 2 and Theorem 3 over all runs.
v.lpSolves = 0; v.sharedViol = 0; v.tripRuns = 0; v.tripViol = 0; v.Eviol = 0; v.Eruns = 0;
v.maxTripRatio = 0;
for k = 1:numel(varargin)
    o = varargin{k};
    if isempty(o), continue; end
    sh = o.shared(:); bd = o.bound(:);
    v.lpSolves = v.lpSolves + sum(bd(isfinite(bd)));
    v.sharedViol = v.sharedViol + nnz(sh(isfinite(sh)) > 0);
    nt = o.ntrips(:); tb = o.tripBound(:); ok = isfinite(nt);
    v.tripRuns = v.tripRuns + nnz(ok); v.tripViol = v.tripViol + nnz(nt(ok) > tb(ok));
    v.maxTripRatio = max(v.maxTripRatio, max(nt(ok)./tb(ok)));
    em = o.Emin(:); er = o.Eres(:); ok = isfinite(em) & o.ncrash(:) == 0;
    v.Eruns = v.Eruns + nnz(ok); v.Eviol = v.Eviol + nnz(em(ok) < er(ok) - 1e-9);
end
end

function printTableMC(mc, cfg)
% LaTeX rows of the Monte Carlo table (makespan and latency J change vs the
% reference: paired mean, 95% interval, wins), printed for main.tex.
ref = cfg.mcRef; b = numel(mc.h);                % largest heterogeneity
fid = 1;
fprintf('\n--- Monte Carlo table rows (h = %.1f) for main.tex ---\n', mc.h(b));
for k = cfg.mcShow
    if k == ref, continue; end
    fprintf(fid, '%s', cfg.methods(k).short);
    for a = 1:numel(mc.N)
        X = squeeze(mc.makespan(a,b,1,:,k)); R = squeeze(mc.makespan(a,b,1,:,ref));
        [m, lo, hi] = MIH.relStats(X, R);
        w = sum(100*(X-R)./R < -0.5);
        fprintf(fid, ' & $%+.1f$ {\\scriptsize$[%+.1f, %+.1f]$} & %d', m, lo, hi, w);
    end
    fprintf(fid, ' \\\\\n');
end
fprintf(fid, '\\midrule\n\\multicolumn{%d}{@{}l}{\\emph{Latency $J$}} \\\\\n', ...
    1 + 2*numel(mc.N));
for k = cfg.mcShow
    if k == ref, continue; end
    fprintf(fid, '%s', cfg.methods(k).short);
    for a = 1:numel(mc.N)
        X = squeeze(mc.auc(a,b,1,:,k)); R = squeeze(mc.auc(a,b,1,:,ref));
        [m, lo, hi] = MIH.relStats(X, R);
        w = sum(100*(X-R)./R < -0.5);
        fprintf(fid, ' & $%+.1f$ {\\scriptsize$[%+.1f, %+.1f]$} & %d', m, lo, hi, w);
    end
    fprintf(fid, ' \\\\\n');
end
end

function printCase(cs, cfg)
% Illustrative mission: makespan, latency J, energy and commitments.
fprintf('\n--- illustrative mission ---\n');
for k = cfg.mcShow
    R = cs.R{k};
    fprintf('%-9s makespan %5.1f s   J %6.0f   energy %4.0f J   commitments %d\n', ...
        cfg.methods(k).short, R.makespan, R.auc, R.Eused, R.ntrips);
end
end

function printPayload(pl, cfg)
% Gain of mass tracking (Proposed vs Frozen) and of Proposed vs the reference.
iE = find(cfg.mcShow == 1); iS = find(cfg.mcShow == cfg.caStaticIdx); iR = find(cfg.mcShow == cfg.mcRef);
fprintf('\n--- payload fraction ---\n');
for a = 1:numel(pl.ell0)
    o = pl.mc{a};
    X = squeeze(o.makespan(1,1,1,:,iE)); Y = squeeze(o.makespan(1,1,1,:,iS)); Z = squeeze(o.makespan(1,1,1,:,iR));
    [m1, l1, h1] = MIH.relStats(X, Y); [m2, l2, h2] = MIH.relStats(X, Z);
    fprintf('payload %.2f kg (fraction %.2f): vs %s %+5.1f%% [%+5.1f, %+5.1f] p=%.3g | vs %s %+5.1f%% [%+5.1f, %+5.1f]\n', ...
        pl.ell0(a), pl.frac(a), cfg.methods(cfg.caStaticIdx).short, m1, l1, h1, signrank(X, Y), ...
        cfg.methods(cfg.mcRef).short, m2, l2, h2);
end
end

function printMismatch(mm)
% Missions with a depleted battery and demand served, without and with margin.
fprintf('\n--- power model error ---\n');
for a = 1:numel(mm.eta)
    fprintf('eta %.1f:', mm.eta(a));
    for b = 1:2
        fprintf('  %s: depleted in %3.0f%% of missions, served %5.1f%% |', mm.mode{b}, ...
            100*mean(squeeze(mm.crash(a,b,:)) > 0), 100*mean(squeeze(mm.served(a,b,:))));
    end
    fprintf('\n');
end
end

function out = expScaling(cfg)
% Planning time per epoch versus graph size and team size.
sz = cfg.scaling.gridSizes; Ns = cfg.scaling.N;
out.sz = sz; out.N = Ns;
G = MIH.grid(20, 20, cfg.mc.graph);                          % JIT warm-up
[ag, sc] = MIH.randomScenario(G, cfg, 10, 0.4, cfg.mc.rho, 1);
MIH.simulate(G, ag, sc, cfg.methods(1)); MIH.simulate(G, ag, sc, cfg.methods(cfg.case.speedOnlyIdx));
out.tplan = nan(numel(sz), numel(Ns)); out.wall = out.tplan; out.tvor = out.tplan;
for a = 1:numel(sz)
    G = MIH.grid(sz(a), sz(a), cfg.mc.graph);
    for b = 1:numel(Ns)
        c2 = cfg; c2.mc.maxTasks = cfg.scaling.tasksPerAgent*Ns(b);
        c2.mc.tasksPerAgent = cfg.scaling.tasksPerAgent;
        c2.mc.E0 = cfg.scaling.E0;
        tpl = zeros(1, cfg.scaling.seeds); wl = tpl; tv = tpl;
        for s = 1:cfg.scaling.seeds
            [ag, sc] = MIH.randomScenario(G, c2, Ns(b), 0.4, cfg.mc.rho, 500 + s);
            w0 = tic; R = MIH.simulate(G, ag, sc, cfg.methods(1)); wl(s) = toc(w0);
            tpl(s) = R.tplan;
            R2 = MIH.simulate(G, ag, sc, cfg.methods(cfg.case.speedOnlyIdx)); tv(s) = R2.tplan;
        end
        out.tplan(a,b) = mean(tpl); out.wall(a,b) = mean(wl); out.tvor(a,b) = mean(tv);
        fprintf('  scaling %dx%d N=%d: %.1f ms/epoch (LP), %.1f ms (Voronoi)\n', ...
            sz(a), sz(a), Ns(b), 1e3*out.tplan(a,b), 1e3*out.tvor(a,b));
    end
end
end

function out = expMismatch(cfg)
% True power = (1+eta) x model power. Feasibility test without a margin
% (kappa = 1) versus the multiplicative margin of Theorem 3 (kappa = 1+eta).
mm = cfg.mismatch;
G = MIH.grid(cfg.mc.grid(1), cfg.mc.grid(2), cfg.mc.graph);
out.eta = mm.eta; out.mode = {'kappa = 1', 'kappa = 1 + eta'};
out.crash = nan(numel(mm.eta), 2, mm.seeds); out.served = out.crash; out.Emin = out.crash;
c2 = cfg; c2.mc.E0 = mm.E0;
for a = 1:numel(mm.eta)
    for b = 1:2
        cr = nan(1, mm.seeds); sv = cr; em = cr;
        parfor s = 1:mm.seeds
            c3 = c2; c3.eta = mm.eta(a);
            [ag, sc] = MIH.randomScenario(G, c3, mm.N, 0.4, cfg.mc.rho, 900 + s);
            if b == 2, sc.kappa = 1 + mm.eta(a); else, sc.kappa = 1; end
            sc.Eres = mm.Eres;
            R = MIH.simulate(G, ag, sc, cfg.methods(1));
            cr(s) = R.ncrash; sv(s) = R.served; em(s) = R.Emin;
        end
        out.crash(a,b,:) = cr; out.served(a,b,:) = sv; out.Emin(a,b,:) = em;
    end
    fprintf('  mismatch eta=%.2f done\n', mm.eta(a));
end
end

%% ======================= 7. plotting =============================
function C = palette()
% Categorical palette (fixed order) and chart ink.
C.cat = [0.165 0.471 0.839; 0.922 0.408 0.204; 0.106 0.686 0.478; 0.929 0.631 0.000;
         0.910 0.482 0.643; 0.000 0.514 0.000; 0.290 0.227 0.655; 0.890 0.286 0.282];
C.ink = [0.043 0.043 0.043]; C.ink2 = [0.322 0.318 0.306]; C.muted = [0.537 0.529 0.506];
C.grid = [0.882 0.878 0.851]; C.axis = [0.765 0.761 0.718];
C.seq = [0.804 0.886 0.984; 0.525 0.714 0.937; 0.165 0.471 0.839; 0.110 0.361 0.671; 0.051 0.212 0.420];
end

function f = newFig(w, h)
f = figure('Units', 'inches', 'Position', [1 1 w h], 'Color', 'w', 'Visible', 'off', ...
           'PaperPositionMode', 'auto');
end

function style(ax)
C = MIH.palette();
set(ax, 'FontName', 'Helvetica', 'FontSize', 8, 'LineWidth', 0.5, 'TickDir', 'out', ...
    'Box', 'off', 'XColor', C.ink2, 'YColor', C.ink2, 'GridColor', C.grid, 'GridAlpha', 1, ...
    'TickLength', [0.015 0.015]);
grid(ax, 'on');
end

function save(f, cfg, name)
if ~exist(cfg.figdir, 'dir'), mkdir(cfg.figdir); end
exportgraphics(f, fullfile(cfg.figdir, [name '.pdf']), 'ContentType', 'vector');
close(f);
end

function figModel(out, cfg)
C = MIH.palette();
f = MIH.newFig(3.5, 1.7);
tl = tiledlayout(f, 1, 2, 'TileSpacing', 'compact', 'Padding', 'compact');
ax = nexttile(tl); hold(ax, 'on');
nk = numel(out.prof);
cmap = interp1(linspace(0, 1, size(C.seq,1)-1), C.seq(2:end,:), linspace(0, 1, 256));
Mlim = [min(out.Mprof) max(out.Mprof)];
for k = 1:nk
    col = interp1(linspace(Mlim(1), Mlim(2), 256), cmap, out.Mprof(k));
    plot(ax, out.prof{k}(1,:), out.prof{k}(2,:), 'Color', col, 'LineWidth', 1.2);
end
colormap(ax, cmap); clim(ax, Mlim);
cb = colorbar(ax, 'eastoutside'); cb.Label.String = 'M (kg)'; cb.FontSize = 7; cb.Ticks = out.Mprof([1 3 5]);
cb.TickDirection = 'out'; cb.Box = 'off';
xlabel(ax, 'time on edge (s)'); ylabel(ax, 'speed (m/s)');
title(ax, '(a) speed over a 1 m edge', 'FontWeight', 'normal', 'FontSize', 8);
MIH.style(ax); ylim(ax, [0 5]);
ax = nexttile(tl); hold(ax, 'on');
plot(ax, out.M, out.te/out.te(1), '-', 'Color', C.cat(1,:), 'LineWidth', 1.2);
plot(ax, out.M, out.ec/out.ec(1), '--', 'Color', C.cat(2,:), 'LineWidth', 1.2);
xlabel(ax, 'total mass M (kg)'); ylabel(ax, 'ratio to empty drone');
title(ax, '(b) edge time and energy', 'FontWeight', 'normal', 'FontSize', 8);
legend(ax, {'time \tau', 'energy \epsilon'}, 'Location', 'northwest', 'Box', 'off', 'FontSize', 7);
MIH.style(ax); set(ax, 'YScale', 'log'); ylim(ax, [1 40]);
MIH.save(f, cfg, 'fig_model');
end

function drawMap(ax, G, sigma, scaleMax)
% Grid vertices (muted dots) and demand vertices (squares sized by demand).
C = MIH.palette();
plot(ax, G.pos(:,1), G.pos(:,2), '.', 'Color', C.grid*0.92, 'MarkerSize', 3);
q = find(sigma > 0);
for k = q'
    s = 3 + 5*sqrt(sigma(k)/scaleMax);
    plot(ax, G.pos(k,1), G.pos(k,2), 's', 'MarkerSize', s, 'MarkerEdgeColor', C.ink, ...
        'MarkerFaceColor', 'none', 'LineWidth', 0.6);
end
axis(ax, 'equal'); xlim(ax, [0.3 G.nx + 0.7]); ylim(ax, [0.3 G.ny + 0.7]);
set(ax, 'XTick', [1 5:5:G.nx], 'YTick', [1 5:5:G.ny]);
end

function figTrajectories(out, cfg)
C = MIH.palette();
G = out.G; s0 = out.sc.sigma0; smax = max(s0);
show = cfg.case.trajMethods;
f = MIH.newFig(7.16, 3.0);
tl = tiledlayout(f, 1, numel(show), 'TileSpacing', 'compact', 'Padding', 'compact');
for w = 1:numel(show)
    k = show(w); R = out.R{k};
    ax = nexttile(tl); hold(ax, 'on');
    MIH.drawMap(ax, G, s0, smax);
    for tr = R.trips
        p = G.pos(tr.path, :);
        jit = 0.12*([cos(2*pi*tr.i/6) sin(2*pi*tr.i/6)]);
        plot(ax, p(:,1) + jit(1), p(:,2) + jit(2), '-', 'Color', [C.cat(tr.i,:) 0.85], 'LineWidth', 1.0);
    end
    for i = 1:numel(out.ag)
        p = G.pos(out.ag(i).start, :);
        plot(ax, p(1), p(2), 'o', 'MarkerSize', 6, 'MarkerFaceColor', C.cat(i,:), 'MarkerEdgeColor', 'w', 'LineWidth', 0.8);
        text(ax, p(1) + 0.55, p(2) + 0.55, sprintf('%d', i), 'FontSize', 7, 'Color', C.ink, 'FontWeight', 'bold');
    end
    title(ax, sprintf('(%c) %s: makespan %.1f s', 'a' + w - 1, cfg.methods(k).label, R.makespan), ...
        'FontWeight', 'normal', 'FontSize', 8);
    MIH.style(ax); grid(ax, 'off');
end
MIH.save(f, cfg, 'fig_traj');
end

function figPartition(out, cfg)
% Same state, two partitions: speed-only time-Voronoi vs capacity-aware.
C = MIH.palette();
G = out.G; S = out.snap; ag = out.ag; N = numel(ag);
sh = max(S.sigma - S.resv, 0); smax = max(out.sc.sigma0);
f = MIH.newFig(7.16, 2.5);
tl = tiledlayout(f, 1, 3, 'TileSpacing', 'compact', 'Padding', 'compact');
names = {'(a) Voronoi with current mass', '(b) capacitated partition (LP)'};
loads = zeros(N, 2);
for w = 1:2
    P = out.Psnap{w};
    ax = nexttile(tl); hold(ax, 'on');
    plot(ax, G.pos(:,1), G.pos(:,2), '.', 'Color', C.grid*0.92, 'MarkerSize', 3);   % plain grid in both panels
    % thin line from each drone to every demand vertex it is assigned (shares included)
    for q = 1:numel(P.T)
        v = P.T(q);
        for i = find(P.Y(:,q) > 1e-9)'
            p0 = G.pos(P.pp(i), :); p1 = G.pos(v, :);
            plot(ax, [p0(1) p1(1)], [p0(2) p1(2)], '-', 'Color', [C.cat(i,:) 0.7], 'LineWidth', 0.7);
        end
    end
    for q = 1:numel(P.T)
        v = P.T(q);
        [ymax, i] = max(P.Y(:,q));
        if ymax <= 0, continue; end
        sz = 3 + 5*sqrt(sh(v)/smax);
        plot(ax, G.pos(v,1), G.pos(v,2), 's', 'MarkerSize', sz, 'MarkerFaceColor', C.cat(i,:), ...
            'MarkerEdgeColor', C.ink, 'LineWidth', 0.5);
    end
    for i = 1:N
        p = G.pos(P.pp(i), :);
        plot(ax, p(1), p(2), 'o', 'MarkerSize', 6, 'MarkerFaceColor', C.cat(i,:), 'MarkerEdgeColor', 'w', 'LineWidth', 0.8);
        text(ax, p(1) + 0.55, p(2) + 0.55, sprintf('%d', i), 'FontSize', 7, 'Color', C.ink, 'FontWeight', 'bold');
    end
    axis(ax, 'equal'); xlim(ax, [0.3 G.nx + 0.7]); ylim(ax, [0.3 G.ny + 0.7]);
    set(ax, 'XTick', [1 5:5:G.nx], 'YTick', [1 5:5:G.ny]);
    title(ax, names{w}, 'FontWeight', 'normal', 'FontSize', 8);
    MIH.style(ax); grid(ax, 'off');
    loads(:, w) = sum(P.Y, 2);
end
ax = nexttile(tl); hold(ax, 'on');
P = out.Psnap{1};
bw = 0.26;
x = 1:N;
b1 = bar(ax, x - bw, P.lp, bw, 'FaceColor', C.axis, 'EdgeColor', 'none');
b2 = bar(ax, x, loads(:,1), bw, 'FaceColor', C.cat(2,:), 'EdgeColor', 'none');
b3 = bar(ax, x + bw, loads(:,2), bw, 'FaceColor', C.cat(1,:), 'EdgeColor', 'none');
xlabel(ax, 'agent'); ylabel(ax, 'payload (kg)');
title(ax, sprintf('(c) load vs. payload at t = %.1f s', S.t), 'FontWeight', 'normal', 'FontSize', 8);
legend(ax, [b1 b2 b3], {'remaining payload', 'load, Voronoi', 'load, capacitated'}, ...
    'Location', 'northwest', 'Box', 'off', 'FontSize', 6.5, 'NumColumns', 1);
set(ax, 'XTick', x); MIH.style(ax); grid(ax, 'off'); ax.YGrid = 'on';
ylim(ax, [0 1.7*max([P.lp(:); loads(:)])]); xlim(ax, [0.4 N + 0.6]);
MIH.save(f, cfg, 'fig_partition');
end

function [tt, L, E, Mm] = stateCurves(R, ag)
% Piecewise-linear payload, energy and mass histories from the trip log.
N = numel(ag); tend = R.makespan;
tt = cell(1,N); L = tt; E = tt; Mm = tt;
for i = 1:N
    ti = 0; li = ag(i).ell0; ei = ag(i).E0;
    for tr = R.trips([R.trips.i] == i)
        ti = [ti tr.t0 tr.ta tr.tf]; %#ok<AGROW>
        li = [li tr.M0-ag(i).mb tr.M0-ag(i).mb tr.M1-ag(i).mb]; %#ok<AGROW>
        ei = [ei tr.E0 tr.E1 tr.E2]; %#ok<AGROW>
    end
    ti = [ti tend]; li = [li li(end)]; ei = [ei ei(end)]; %#ok<AGROW>
    tt{i} = ti; L{i} = li; E{i} = ei; Mm{i} = li + ag(i).mb;
end
end

function labelEnds(ax, x, y, labels, gap)
% Direct labels at line ends, nudged apart vertically.
[ys, o] = sort(y(:)');
for k = 2:numel(ys), ys(k) = max(ys(k), ys(k-1) + gap); end
C = MIH.palette();
for k = 1:numel(o)
    text(ax, x(o(k)), ys(k), [' ' labels{o(k)}], 'FontSize', 7, 'Color', C.ink2, 'VerticalAlignment', 'middle');
end
end

function figStates(out, cfg)
C = MIH.palette();
R = out.R{1}; ag = out.ag; N = numel(ag);
[tt, L, E] = MIH.stateCurves(R, ag);
[ttI, LI] = MIH.stateCurves(out.RI, out.agI);
lab = compose('%d', 1:N);
f = MIH.newFig(7.16, 1.9);
tl = tiledlayout(f, 1, 3, 'TileSpacing', 'compact', 'Padding', 'compact');
ax = nexttile(tl); hold(ax, 'on');
for i = 1:N, plot(ax, tt{i}, L{i}, '-', 'Color', C.cat(i,:), 'LineWidth', 1.1); end
MIH.labelEnds(ax, cellfun(@(x) x(end), tt), cellfun(@(x) x(end), L), lab, 0.085);
xlabel(ax, 't (s)'); ylabel(ax, 'payload (kg)');
title(ax, '(a) payload, proposed method', 'FontWeight', 'normal', 'FontSize', 8); MIH.style(ax);
xlim(ax, [0 R.makespan*1.08]);
ax = nexttile(tl); hold(ax, 'on');
for i = 1:N, plot(ax, tt{i}, E{i}, '-', 'Color', C.cat(i,:), 'LineWidth', 1.1); end
MIH.labelEnds(ax, cellfun(@(x) x(end), tt), cellfun(@(x) x(end), E), lab, 17);
yline(ax, out.sc.Eres, ':', 'Color', C.muted, 'LineWidth', 0.8);
xlabel(ax, 't (s)'); ylabel(ax, 'battery energy (J)');
title(ax, '(b) remaining energy, proposed method', 'FontWeight', 'normal', 'FontSize', 8); MIH.style(ax);
xlim(ax, [0 R.makespan*1.08]); ylim(ax, [0 max([ag.E0])*1.05]);
ax = nexttile(tl); hold(ax, 'on');
[tg, cv] = MIH.cvEdgeTime(tt, L, ag);
[tgI, cvI] = MIH.cvEdgeTime(ttI, LI, out.agI);
plot(ax, tg, 100*cv, '-', 'Color', C.cat(1,:), 'LineWidth', 1.2);
plot(ax, tgI, 100*cvI, '--', 'Color', C.cat(2,:), 'LineWidth', 1.2);
legend(ax, {'heterogeneous team', 'identical team'}, 'Location', 'southeast', 'Box', 'off', 'FontSize', 7);
xlabel(ax, 't (s)'); ylabel(ax, 'CV of edge time (%)');
title(ax, '(c) heterogeneity index', 'FontWeight', 'normal', 'FontSize', 8); MIH.style(ax);
ylim(ax, [0 max([cv cvI])*100*1.15]);
MIH.save(f, cfg, 'fig_states');
end

function [tg, cv] = cvEdgeTime(tt, L, ag)
tend = max(cellfun(@(x) x(end), tt));
tg = linspace(0, tend, 400);
tau = zeros(numel(ag), numel(tg));
for i = 1:numel(ag)
    [tu, iu] = unique(tt{i}, 'last');
    li = interp1(tu, L{i}(iu), tg, 'previous', 'extrap');
    li(tg <= tu(1)) = L{i}(1);
    for k = 1:numel(tg)
        tau(i,k) = MIH.edge(1, ag(i).mb + max(li(k), 0), ag(i));
    end
end
cv = std(tau, 0, 1) ./ mean(tau, 1);
end

function names = legendNames(cfg, idx)
names = {cfg.methods(idx).short};
end

function figResidual(out, cfg)
C = MIH.palette();
ord = cfg.case.residualMethods;
f = MIH.newFig(3.5, 1.95);
tl = tiledlayout(f, 1, 2, 'TileSpacing', 'compact', 'Padding', 'compact');
tot = out.R{1}.curve(1,2);
R1 = out.R{1}.curve;
tz = R1(find(R1(:,2) < 0.2*tot, 1), 1);
tend = max(cellfun(@(R) R.makespan, out.R(ord)));
mk = 'osd^v';
hs = gobjects(1, numel(ord));
for w = 1:2
    ax = nexttile(tl); hold(ax, 'on');
    for z = numel(ord):-1:1
        k = ord(z); cv = out.R{k}.curve;
        hs(z) = stairs(ax, cv(:,1), cv(:,2), '-', 'Color', C.cat(k,:), 'LineWidth', 1.1);
        plot(ax, cv(end,1), cv(end,2), mk(z), 'Color', C.cat(k,:), 'MarkerFaceColor', C.cat(k,:), 'MarkerSize', 3.5);
    end
    xlabel(ax, 't (s)');
    if w == 1
        ylabel(ax, 'unserved demand');
        title(ax, '(a) full mission', 'FontWeight', 'normal', 'FontSize', 8);
        xlim(ax, [0 tend*1.03]);
    else
        title(ax, '(b) final phase', 'FontWeight', 'normal', 'FontSize', 8);
        yz = max(cellfun(@(R) max(R.curve(R.curve(:,1) >= tz, 2)), out.R(ord)));
        xlim(ax, [tz tend*1.03]); ylim(ax, [0 1.1*yz]);
    end
    MIH.style(ax);
end
lg = legend(hs, MIH.legendNames(cfg, ord), 'Orientation', 'horizontal', 'Box', 'off', 'FontSize', 6.5, 'NumColumns', 3);
lg.Layout.Tile = 'north';
MIH.save(f, cfg, 'fig_residual');
end

function [m, lo, hi] = relStats(X, ref)
% mean and 95% CI (t) of the paired relative change (%) of X vs ref.
d = 100*(X - ref)./ref;
d = d(isfinite(d));
m = mean(d); se = std(d)/sqrt(numel(d)); q = tinv(0.975, max(numel(d)-1, 1));
lo = m - q*se; hi = m + q*se;
end

function figMonteCarlo(mc, cfg)
C = MIH.palette();
mk = 'osd^v><';
ref = cfg.mcRef;
show = cfg.mcShow;
f = MIH.newFig(7.16, 2.2);
tl = tiledlayout(f, 1, numel(mc.h), 'TileSpacing', 'compact', 'Padding', 'compact');
hs = gobjects(1, numel(show));
for b = 1:numel(mc.h)
    ax = nexttile(tl); hold(ax, 'on');
    yline(ax, 0, '-', 'Color', C.axis, 'LineWidth', 0.6);
    for w = 1:numel(show)
        k = show(w);
        mm = nan(1, numel(mc.N)); lo = mm; hi = mm;
        for a = 1:numel(mc.N)
            X = squeeze(mc.makespan(a,b,1,:,k)); Rf = squeeze(mc.makespan(a,b,1,:,ref));
            [mm(a), lo(a), hi(a)] = MIH.relStats(X, Rf);
        end
        x = (1:numel(mc.N)) + 0.08*(w - (numel(show)+1)/2);
        errorbar(ax, x, mm, mm - lo, hi - mm, 'LineStyle', 'none', 'Color', C.cat(k,:), 'LineWidth', 0.8, 'CapSize', 0);
        hs(w) = plot(ax, x, mm, ['-' mk(w)], 'Color', C.cat(k,:), 'MarkerFaceColor', C.cat(k,:), 'MarkerSize', 4, 'LineWidth', 1.0);
    end
    set(ax, 'XTick', 1:numel(mc.N), 'XTickLabel', string(mc.N)); xlim(ax, [0.6 numel(mc.N) + 0.4]);
    xlabel(ax, 'team size N');
    if b == 1, ylabel(ax, sprintf('makespan change vs. %s (%%)', cfg.methods(ref).short)); end
    title(ax, sprintf('(%c) heterogeneity h = %.1f', 'a' + b - 1, mc.h(b)), 'FontWeight', 'normal', 'FontSize', 8);
    MIH.style(ax);
end
linkaxes(findobj(tl, 'Type', 'axes'), 'y');
lg = legend(hs, MIH.legendNames(cfg, show), 'Orientation', 'horizontal', 'Box', 'off', 'FontSize', 7);
lg.Layout.Tile = 'north';
MIH.save(f, cfg, 'fig_montecarlo');
end

function figDemand(dm, cfg)
C = MIH.palette();
mk = 'osd^v><';
ref = cfg.mcRef; show = cfg.mcShow;
f = MIH.newFig(3.5, 2.1);
ax = axes(f); hold(ax, 'on');
yline(ax, 0, '-', 'Color', C.axis, 'LineWidth', 0.6);
xline(ax, 1, ':', 'Color', C.muted, 'LineWidth', 0.8);
hs = gobjects(1, numel(show));
for w = 1:numel(show)
    k = show(w);
    mm = nan(1, numel(dm.rho)); lo = mm; hi = mm;
    for r = 1:numel(dm.rho)
        X = squeeze(dm.makespan(1,1,r,:,k)); Rf = squeeze(dm.makespan(1,1,r,:,ref));
        [mm(r), lo(r), hi(r)] = MIH.relStats(X, Rf);
    end
    x = dm.rho + 0.012*(w - (numel(show)+1)/2);
    errorbar(ax, x, mm, mm - lo, hi - mm, 'LineStyle', 'none', 'Color', C.cat(k,:), 'LineWidth', 0.8, 'CapSize', 0);
    hs(w) = plot(ax, x, mm, ['-' mk(w)], 'Color', C.cat(k,:), 'MarkerFaceColor', C.cat(k,:), 'MarkerSize', 4, 'LineWidth', 1.0);
end
yl = ylim(ax);
text(ax, 1.02, yl(2) - 0.06*diff(yl), 'too little liquid', 'FontSize', 7, 'Color', C.ink2, 'VerticalAlignment', 'top');
xlabel(ax, 'liquid ratio \rho'); ylabel(ax, sprintf('makespan change vs. %s (%%)', cfg.methods(ref).short));
legend(ax, hs, MIH.legendNames(cfg, show), 'Location', 'southoutside', 'Orientation', 'horizontal', 'NumColumns', 3, 'Box', 'off', 'FontSize', 6.5);
MIH.style(ax); xlim(ax, [min(dm.rho) - 0.05, max(dm.rho) + 0.05]);
MIH.save(f, cfg, 'fig_demand');
end

function figScaling(sc, cfg)
C = MIH.palette();
mk = 'osd^v';
f = MIH.newFig(3.5, 1.95);
ax = axes(f); hold(ax, 'on');
nV = sc.sz.^2;
hs = gobjects(1, numel(sc.N) + 1);
for b = 1:numel(sc.N)
    hs(b) = plot(ax, nV, 1e3*sc.tplan(:,b), ['-' mk(b)], 'Color', C.cat(b,:), 'MarkerFaceColor', C.cat(b,:), 'MarkerSize', 4, 'LineWidth', 1.0);
end
hs(end) = plot(ax, nV, 1e3*sc.tvor(:,end), '--', 'Color', C.muted, 'LineWidth', 1.0);
set(ax, 'XScale', 'log', 'YScale', 'log');
xlabel(ax, 'number of vertices |V|'); ylabel(ax, 'planning time per solve (ms)');
legend(ax, hs, [compose('proposed, N = %d', sc.N), {sprintf('Voronoi, N = %d', sc.N(end))}], ...
    'Location', 'northwest', 'Box', 'off', 'FontSize', 6.5);
MIH.style(ax); xlim(ax, [min(nV)*0.8 max(nV)*1.25]);
MIH.save(f, cfg, 'fig_scaling');
end

end
end
