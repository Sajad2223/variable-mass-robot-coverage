% Pilot: does tracking EVOLVING heterogeneity (current mass) beat
% static-heterogeneity and homogeneous planners?  Same physics for all.
src = '/Users/sajadahmadi/Library/CloudStorage/OneDrive-ClemsonUniversity/Projects/Varying mass 2/VaryingMass-main';
paras.A = 1; paras.g = 9.81; paras.T = 2*9.81; paras.alpha = 0.004;
paras.c0 = 1; paras.c1 = 1; paras.d = 1; paras.task_time_cost = 2;
S = load(fullfile(src,'graph_info.mat'));
G = digraph(S.dSquareGraphAdj);
base.D = distances(G);
base.succ = arrayfun(@(i) successors(G,i)', 1:numnodes(G), 'UniformOutput', false);
base.paras = paras;
base.max_iter = 20000;
planners = {'homog','static','evolving'};
d6 = load(fullfile(src,'TestCode6','density.mat'));
den6 = reshape(d6.den, [], 1);

auc = @(o) sum(o.hist_den(1:end-1) .* diff(o.hist_t));

%% A) Paper scenarios
fprintf('=== A) Paper scenarios (6 drones, 24 demand nodes) ===\n');
sc = {
  'Case1 (paper)',        [1.2 1.2 1.0 1.0 1.2 1.2], [150 150 200 200 150 150]
  'Case2 (paper)',        [0.9 0.9 1.2 1.2 0.9 0.9], [150 150 200 200 150 150]
  'Identical start',      1.2*ones(1,6),             200*ones(1,6)
  };
for s = 1:size(sc,1)
    fprintf('%s\n', sc{s,1});
    for p = 1:3
        cfg = base; cfg.den = den6; cfg.r_init = [1 20 201 220 381 400];
        cfg.M0 = sc{s,2}; cfg.M_min = 0.3*ones(1,6); cfg.E0 = sc{s,3};
        cfg.planner = planners{p};
        o = sim_vm(cfg);
        fprintf('   %-9s makespan=%6.2f s  unmet-demand-AUC=%7.0f  E_used=%6.1f J  Emin=%6.1f  residual=%g  Mfinal=%s\n', ...
            planners{p}, o.t_done, auc(o), o.E_used, min(o.Emin), o.residual, mat2str(o.M_final,2));
    end
end

%% B) Heterogeneity-strength sweep + team size (random scenarios)
fprintf('\n=== B) Random scenarios: 30 demand nodes, random starts, generous battery ===\n');
nseed = 40;
teams = [6 12 20];
hs = [0 0.2 0.4];
R = struct();
for nr = teams
  for h = hs
    res = nan(nseed, 3, 3); % seed x planner x [makespan auc Eused]
    for seed = 1:nseed
        rng(1000*nr + 100*h*10 + seed);
        nodes = randperm(400, 30);
        den = zeros(400,1); den(nodes) = randi([10 60], 30, 1);
        M0 = 1.1 + h*(2*rand(1,nr) - 1);            % 1.1 +- h kg
        Mmin = 0.3*ones(1,nr);
        cap = sum(M0 - Mmin);
        den = den * (0.6*cap/paras.alpha) / sum(den);  % demand = 60% of team payload
        r0 = randperm(400, nr);
        for p = 1:3
            cfg = base; cfg.den = den; cfg.r_init = r0; cfg.M0 = M0; cfg.M_min = Mmin;
            cfg.E0 = 1000*ones(1,nr); cfg.planner = planners{p};
            o = sim_vm(cfg);
            res(seed,p,:) = [o.t_done, auc(o), o.E_used];
        end
    end
    key = sprintf('n%d_h%02d', nr, round(10*h));
    R.(key) = res;
    imp_ms_static = 100*(res(:,2,1) - res(:,3,1))./res(:,2,1);
    imp_ms_homog  = 100*(res(:,1,1) - res(:,3,1))./res(:,1,1);
    imp_auc_static = 100*(res(:,2,2) - res(:,3,2))./res(:,2,2);
    imp_auc_homog  = 100*(res(:,1,2) - res(:,3,2))./res(:,1,2);
    fprintf('n=%2d h=%.1f | makespan: homog %5.1f  static %5.1f  evolving %5.1f s | evolving vs static: %+5.1f%% (median %+5.1f, wins %2d/%d) | vs homog: %+5.1f%% | AUC vs static %+5.1f%%, vs homog %+5.1f%% | incomplete=%d\n', ...
        nr, h, mean(res(:,1,1),'omitnan'), mean(res(:,2,1),'omitnan'), mean(res(:,3,1),'omitnan'), ...
        mean(imp_ms_static,'omitnan'), median(imp_ms_static,'omitnan'), sum(imp_ms_static > 0), nseed, ...
        mean(imp_ms_homog,'omitnan'), mean(imp_auc_static,'omitnan'), mean(imp_auc_homog,'omitnan'), sum(isnan(res(:)))/3);
  end
end
save('pilot_results.mat', 'R', 'teams', 'hs', 'nseed');
