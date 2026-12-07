% Validate fast simulator against the saved TestCode6 results and vpasolve.
src = '/Users/sajadahmadi/Library/CloudStorage/OneDrive-ClemsonUniversity/Projects/Varying mass 2/VaryingMass-main';
paras.A = 1; paras.g = 9.81; paras.T = 2*9.81; paras.alpha = 0.004;
paras.c0 = 1; paras.c1 = 1; paras.d = 1; paras.task_time_cost = 2;

% 1) closed-form block time vs vpasolve (original method)
for m = [0.3 0.6 1.0 1.2 1.5 1.99]
    s = blk(m, paras);
    a = paras.A/m; b = sqrt(paras.T^2-m^2*paras.g^2)/m; k = sqrt(b/a);
    syms vm td te
    v = vpasolve([k*tanh(sqrt(a*b)*td) == vm, te == atan(vm/k)/sqrt(a*b) + td, ...
        k/sqrt(a*b)*log(cosh(sqrt(a*b)*td)) - k/sqrt(a*b)*log(cos(sqrt(a*b)*(td-te))) == 1], [vm, td, te], [0 Inf; 0 Inf; 0 Inf]);
    fprintf('m=%.2f  te(fast)=%.5f  te(vpasolve)=%.5f  vs=%.3f  ec=%.3f J/edge\n', m, s.te, double(v.te), s.vs, s.ec);
end

% 2) reproduce Case 1 / Case 2
S = load(fullfile(src,'graph_info.mat'));
G = digraph(S.dSquareGraphAdj);
cfg.D = distances(G);
cfg.succ = arrayfun(@(i) successors(G,i)', 1:numnodes(G), 'UniformOutput', false);
d6 = load(fullfile(src,'TestCode6','density.mat'));
cfg.den = reshape(d6.den, [], 1);
cfg.paras = paras;
cfg.r_init = [1 20 201 220 381 400];
cfg.M_min = 0.3*ones(1,6);
cfg.E0 = [150 150 200 200 150 150];
cfg.max_iter = 5000;
cfg.planner = 'evolving';

cfg.M0 = [1.2 1.2 1.0 1.0 1.2 1.2];
tic; o1 = sim_vm(cfg); t1 = toc;
fprintf('\nCase1 fast: t_done=%.2f s, residual=%.3g, M_final=%s, E_final=%s (%.1fs)\n', o1.t_done, o1.residual, mat2str(o1.M_final,3), mat2str(o1.E_final,4), t1);
fprintf('Case1 saved:                M_final=[0.6 1.12 0.4 0.48 1.04 0.6]\n');
cfg.M0 = [0.9 0.9 1.2 1.2 0.9 0.9];
o2 = sim_vm(cfg);
fprintf('Case2 fast: t_done=%.2f s, residual=%.3g, M_final=%s, E_final=%s\n', o2.t_done, o2.residual, mat2str(o2.M_final,3), mat2str(o2.E_final,4));
fprintf('Case2 saved:                M_final=[0.3 0.34 0.64 1.12 0.74 0.3]\n');
