L = load('ablation_results.mat');
ks = fieldnames(L.store);
pairs = [9 7; 9 6; 8 7; 7 2; 3 2];  % (a vs b) indices into V
for k = 1:numel(ks)
    res = L.store.(ks{k});
    fprintf('-- %s --\n', ks{k});
    for p = 1:size(pairs,1)
        a = pairs(p,1); b = pairs(p,2);
        d = 100*(res(:,a,1) - res(:,b,1))./res(:,b,1);
        da = 100*(res(:,a,2) - res(:,b,2))./res(:,b,2);
        pv = signrank(res(:,a,1), res(:,b,1));
        pva = signrank(res(:,a,2), res(:,b,2));
        fprintf('  %-28s vs %-26s makespan %+6.1f%% (median %+6.1f, p=%.3g)  AUC %+6.1f%% (p=%.3g)\n', ...
            L.V{a,1}, L.V{b,1}, mean(d), median(d), pv, mean(da), pva);
    end
end
