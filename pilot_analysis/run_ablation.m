% Ablation: which part of mass-awareness hurts, and does payload-capacity awareness fix it?
src = '/Users/sajadahmadi/Library/CloudStorage/OneDrive-ClemsonUniversity/Projects/Varying mass 2/VaryingMass-main';
paras.A = 1; paras.g = 9.81; paras.T = 2*9.81; paras.alpha = 0.004;
paras.c0 = 1; paras.c1 = 1; paras.d = 1; paras.task_time_cost = 2;
S = load(fullfile(src,'graph_info.mat'));
G = digraph(S.dSquareGraphAdj);
base.D = distances(G);
base.succ = arrayfun(@(i) successors(G,i)', 1:numnodes(G), 'UniformOutput', false);
base.paras = paras; base.max_iter = 20000;
d6 = load(fullfile(src,'TestCode6','density.mat')); den6 = reshape(d6.den, [], 1);
auc = @(o) sum(o.hist_den(1:end-1) .* diff(o.hist_t));

% name, part_mass, target_mass, capacity
V = {
 'homog (hop Voronoi)',          'nominal', 'fixed',   false
 'static het. (M0 frozen)',      'initial', 'fixed',   false
 'paper: evolving part+target',  'current', 'current', false
 'evolving partition only',      'current', 'fixed',   false
 'evolving target only',         'initial', 'current', false
 'homog + capacity',             'nominal', 'fixed',   true
 'static + capacity',            'initial', 'fixed',   true
 'evolving part + capacity',     'current', 'fixed',   true
 'paper + capacity',             'current', 'current', true
 };
nv = size(V,1);

fprintf('=== Paper scenarios: makespan (s) / unmet-demand AUC ===\n');
sc = {'Case1', [1.2 1.2 1.0 1.0 1.2 1.2], [150 150 200 200 150 150]
      'Case2', [0.9 0.9 1.2 1.2 0.9 0.9], [150 150 200 200 150 150]
      'Identical', 1.2*ones(1,6), 200*ones(1,6)};
for v = 1:nv
    fprintf('%-30s', V{v,1});
    for s = 1:3
        cfg = base; cfg.den = den6; cfg.r_init = [1 20 201 220 381 400];
        cfg.M0 = sc{s,2}; cfg.M_min = 0.3*ones(1,6); cfg.E0 = sc{s,3};
        cfg.part_mass = V{v,2}; cfg.target_mass = V{v,3}; cfg.capacity = V{v,4};
        o = sim_vm2(cfg);
        fprintf(' | %s %6.2f / %5.0f', sc{s,1}, o.t_done, auc(o));
    end
    fprintf('\n');
end

fprintf('\n=== Random scenarios (40 seeds each): mean makespan, mean AUC, %% change vs static het. ===\n');
nseed = 40;
cases = [6 0.4; 12 0.4; 20 0.4; 12 0.0];
store = struct();
for c = 1:size(cases,1)
    nr = cases(c,1); h = cases(c,2);
    res = nan(nseed, nv, 2);
    for seed = 1:nseed
        rng(7000 + 97*nr + round(10*h)*13 + seed);
        nodes = randperm(400, 30);
        den = zeros(400,1); den(nodes) = randi([10 60], 30, 1);
        M0 = 1.1 + h*(2*rand(1,nr) - 1);
        Mmin = 0.3*ones(1,nr);
        den = den * (0.6*sum(M0 - Mmin)/paras.alpha) / sum(den);
        r0 = randperm(400, nr);
        for v = 1:nv
            cfg = base; cfg.den = den; cfg.r_init = r0; cfg.M0 = M0; cfg.M_min = Mmin;
            cfg.E0 = 1000*ones(1,nr);
            cfg.part_mass = V{v,2}; cfg.target_mass = V{v,3}; cfg.capacity = V{v,4};
            o = sim_vm2(cfg);
            res(seed,v,:) = [o.t_done, auc(o)];
        end
    end
    store.(sprintf('n%d_h%02d', nr, round(10*h))) = res;
    fprintf('\n-- n=%d, h=%.1f --\n', nr, h);
    ref = res(:,2,:);
    for v = 1:nv
        dms = 100*(res(:,v,1) - ref(:,1,1))./ref(:,1,1);
        dau = 100*(res(:,v,2) - ref(:,1,2))./ref(:,1,2);
        fprintf('%-30s makespan %6.1f s (%+6.1f%%, better in %2d/%d)  AUC %7.0f (%+6.1f%%)\n', V{v,1}, ...
            mean(res(:,v,1)), mean(dms), sum(dms < -0.5), nseed, mean(res(:,v,2)), mean(dau));
    end
end
save('ablation_results.mat', 'store', 'V', 'cases', 'nseed');
