%% main_mih.m
% Coverage control over graphs with mission-induced heterogeneity.
% All settings are in the CONFIG block below; all code lives in MIH.m.
% Running this script reproduces every figure of the paper (written to
% ../Paper_v2/figs), prints the numbers and table rows used in the text, and
% saves the raw results to results_mih.mat.
clear; close all; clc;

%% ============================ CONFIG =================================
% ---- what to run (set false to reuse results from cfg.resfile) ----
cfg.run.model     = true;    % Fig. edge time/energy vs mass (Lemma 1)
cfg.run.case      = true;    % illustrative 6-agent scenario
cfg.run.mc        = true;    % team size x heterogeneity Monte Carlo
cfg.run.demand    = true;    % demand-to-payload ratio sweep
cfg.run.payload   = true;    % payload-fraction sweep (value of mass tracking)
cfg.run.target    = true;    % target-selection rule ablation
cfg.run.scaling   = true;    % planning time vs graph and team size
cfg.run.mismatch  = true;    % energy-model mismatch and reserve margin
cfg.parallel      = true;    % parfor over Monte Carlo seeds

% ---- output ----
here = fileparts(mfilename('fullpath'));
cfg.figdir  = fullfile(here, '..', 'Paper_v2', 'figs');
cfg.resfile = fullfile(here, 'results_mih.mat');

% ---- nominal agent (quadrotor sprayer) ----
cfg.agent.A     = 1;          % drag coefficient A_coef (N s^2/m^2)
cfg.agent.Tp    = 2*9.81;     % permissible total thrust T_p (N)
cfg.agent.g     = 9.81;       % gravity (m/s^2)
cfg.agent.c0    = 1;          % power coefficient c_0 (W/kg)
cfg.agent.c1    = 1;          % power coefficient c_1 (W s/(m kg))
cfg.agent.mb    = 0.3;        % body (empty) mass m_b (kg)
cfg.agent.start = 1; cfg.agent.ell0 = 0; cfg.agent.E0 = 0;   % per-agent fields

% ---- mission ----
cfg.alpha = 0.004;            % liquid per unit demand (kg)
cfg.ts    = 2;                % service (spraying) time per visit (s)
cfg.Eres  = 5;                % battery reserve E_res (J)
cfg.eta   = 0;                % true/model power mismatch (0 = exact model)
cfg.kappa = 1;                % energy margin: commit only if kappa*E_model + E_res <= E

% ---- methods: assignment x mass used in the metric x target rule ----
cfg.methods = struct( ...
  'label',  {'Proposed', 'Voronoi with current mass', 'Voronoi with initial mass', ...
             'Voronoi with hop distance', 'Capacitated with frozen mass', ...
             'Proposed with nearest target', 'Proposed with earlier target rule'}, ...
  'short',  {'Proposed', 'Speed', 'Static', 'Uniform', 'Frozen', 'Nearest', 'Earlier'}, ...
  'assign', {'lp', 'voronoi', 'voronoi', 'voronoi', 'lp', 'lp', 'lp'}, ...
  'mass',   {'current', 'current', 'initial', 'nominal', 'initial', 'current', 'current'}, ...
  'target', {'lookahead', 'lookahead', 'lookahead', 'lookahead', 'lookahead', 'nearest', 'paper'});
cfg.mcShow      = 1:5;        % methods in the main comparisons
cfg.mcRef       = 3;          % reference for relative changes (static heterogeneity)
cfg.caStaticIdx = 5;          % capacitated partition with frozen mass (ablation)

% ---- Lemma 1 figure ----
cfg.model.Mprofiles = [0.3 0.7 1.1 1.5 1.8];

% ---- illustrative scenario (paper demand map, 20x20 one-way grid) ----
cfg.case.grid   = [20 20];
cfg.case.graph  = 'oneway';
cfg.case.starts = [1 20 201 220 381 400];
cfg.case.ell0   = [0.5 0.5 0.9 0.9 0.5 0.5];          % initial payload (kg)
cfg.case.E0     = [150 150 200 200 150 150];          % battery (J)
cfg.case.Tp     = [19.62 19.62 21.6 21.6 19.62 19.62]; % thrust (N)
cfg.case.A      = [1 1 1.2 1.2 1 1];                  % drag coefficient
cfg.case.tSnap  = 2:2:20;     % candidate snapshot times (s); the figure shows the
                              % one where the speed-only partition overloads most
cfg.case.speedOnlyIdx    = 2;
cfg.case.trajMethods     = [2 1];
cfg.case.residualMethods = [1 2 3 4 5];

% ---- Monte Carlo ----
cfg.mc.grid          = [20 20];
cfg.mc.graph         = 'oneway';
cfg.mc.N             = [6 12 24 48];
cfg.mc.h             = [0 0.2 0.4];   % heterogeneity strength
cfg.mc.rho           = 0.6;           % demand / team payload
cfg.mc.seeds         = 40;
cfg.mc.tasksPerAgent = 4;
cfg.mc.maxTasks      = 160;
cfg.mc.ell0          = 0.8;           % mean payload (kg)
cfg.mc.paramSpread   = 0.25;          % thrust/drag spread = paramSpread*h
cfg.mc.energySpread  = 0.5;           % battery spread = energySpread*h
cfg.mc.E0            = 400;           % mean battery (J)
cfg.mc.sigmaRange    = [10 60];       % raw demand weights before scaling

% ---- demand-to-payload sweep ----
cfg.demand.N = 12; cfg.demand.h = 0.4;
cfg.demand.rho = [0.3 0.5 0.7 0.9 1.1 1.3];

% ---- payload-fraction sweep ----
cfg.payload.N = 12; cfg.payload.h = 0.4; cfg.payload.seeds = 40;
cfg.payload.ell0 = [0.3 0.5 0.7 0.9 1.1];

% ---- target-rule ablation ----
cfg.target.N = [12 24]; cfg.target.h = 0.4; cfg.target.methods = [1 6 7];

% ---- scalability ----
cfg.scaling.gridSizes = [20 40 60 80 100];
cfg.scaling.N = [10 25 50];
cfg.scaling.tasksPerAgent = 4;
cfg.scaling.E0 = 1e4;
cfg.scaling.seeds = 2;

% ---- model mismatch ----
cfg.mismatch.eta = [0 0.1 0.2 0.3];
cfg.mismatch.N = 12; cfg.mismatch.E0 = 45; cfg.mismatch.seeds = 40;
cfg.mismatch.Eres = 0;        % no fixed reserve, so the margin kappa is the only protection

%% ============================ RUN ====================================
addpath(here);
if exist(cfg.resfile, 'file'), res = load(cfg.resfile); else, res = struct(); end
if cfg.parallel && isempty(gcp('nocreate')), parpool('Processes'); end
if ~cfg.parallel, ps = parallel.Settings; ps.Pool.AutoCreate = false; end
T0 = tic;

if cfg.run.model
    fprintf('Model figure\n');
    res.model = MIH.expModel(cfg);
end
MIH.figModel(res.model, cfg);

if cfg.run.case
    fprintf('Illustrative scenario\n');
    res.scen = MIH.expCase(cfg);
end
MIH.figTrajectories(res.scen, cfg);
MIH.figPartition(res.scen, cfg);
MIH.figStates(res.scen, cfg);
MIH.figResidual(res.scen, cfg);

if cfg.run.mc
    fprintf('Monte Carlo\n');
    res.mc = MIH.expMonteCarlo(cfg, cfg.mc.N, cfg.mc.h, cfg.mc.rho, cfg.methods(1:5), 1:cfg.mc.seeds);
end
MIH.figMonteCarlo(res.mc, cfg);

if cfg.run.demand
    fprintf('Demand sweep\n');
    res.demand = MIH.expMonteCarlo(cfg, cfg.demand.N, cfg.demand.h, cfg.demand.rho, cfg.methods(1:5), 1:cfg.mc.seeds);
end
MIH.figDemand(res.demand, cfg);

if cfg.run.payload
    fprintf('Payload sweep\n');
    res.payload = MIH.expPayload(cfg);
end

if cfg.run.target
    fprintf('Target-rule ablation\n');
    res.target = MIH.expMonteCarlo(cfg, cfg.target.N, cfg.target.h, cfg.mc.rho, cfg.methods(cfg.target.methods), 1:cfg.mc.seeds);
end

if cfg.run.scaling
    fprintf('Scalability\n');
    res.scaling = MIH.expScaling(cfg);
end
MIH.figScaling(res.scaling, cfg);

if cfg.run.mismatch
    fprintf('Model mismatch\n');
    res.mismatch = MIH.expMismatch(cfg);
end

save(cfg.resfile, '-struct', 'res');

%% ============================ REPORT =================================
MIH.printCase(res.scen, cfg);
MIH.printTableMC(res.mc, cfg);
MIH.printPayload(res.payload, cfg);
MIH.printMismatch(res.mismatch);
v = MIH.verifyTheory(res.mc, res.demand, res.target);
fprintf('\n--- theory checks over all Monte Carlo runs ---\n');
fprintf('Thm 1(b): %d LP solves, %d with more than N-1 shared vertices\n', v.lpSolves, v.sharedViol);
fprintf('Thm 2   : %d runs, %d exceed |T0|+N commitments (max ratio %.2f)\n', v.tripRuns, v.tripViol, v.maxTripRatio);
fprintf('Thm 3   : %d runs, %d with battery below E_res\n', v.Eruns, v.Eviol);
tg = res.target;
for a = 1:numel(tg.N)
    fprintf('target rules, N=%d:', tg.N(a));
    for k = 1:numel(tg.methods)
        fprintf('  %s makespan %.1f s, J %.0f |', cfg.methods(cfg.target.methods(k)).short, ...
            mean(squeeze(tg.makespan(a,1,1,:,k))), mean(squeeze(tg.auc(a,1,1,:,k))));
    end
    fprintf('\n');
end
fprintf('Total time %.1f min\n', toc(T0)/60);
