% verify_numbers.m -- recompute every number quoted in the manuscript from
% the saved results (results/*.mat) and the typical trial used in the figures.
function verify_numbers()
here = fileparts(mfilename('fullpath')); RES = fullfile(here,'results');
R = load(fullfile(RES,'mc_results.mat')); A = R.A; S = R.S; names = R.names;
W = load(fullfile(RES,'sweep_results.mat')); F = load(fullfile(RES,'funnel_sweep.mat'));
MC = size(A.RMSE1,1); N = S.N;
fprintf('Trials: %d, rho_inf = %.3f\nBandwidth factors kappa: %s\n\n', MC, S.rhoi(1), sprintf('%.4f ', S.kappa));

% ---- tuning protocol ----
if exist(fullfile(RES,'gain_tuning.mat'),'file')
    G = load(fullfile(RES,'gain_tuning.mat'));
    fprintf('Tuning trials: selected kappa and mean RMSE_sum on the tuning trials\n');
    for c = 1:6
        fprintf('  %-10s kappa %.4f  RMSE %.2f mrad  max sat %.3f %%  saturation condition dropped: %d\n', ...
            names{c}, G.kgrid(G.sel(c)), 1e3*G.RM(c,G.sel(c)), G.SM(c,G.sel(c)), G.dropped(c));
    end
    if isfield(G, 'ND8')
        fprintf('  MF-PPC: %d settings (%d x %d), without divergence in all tuning trials: %d, also without violation: %d\n', ...
            numel(G.ND8), size(G.ND8,1), size(G.ND8,2), sum(G.ND8(:)==0), sum(G.ND8(:)==0 & G.NV8(:)==0));
        fprintf('  MF-PPC: diverged trials per setting, min %d max %d (of %d); grid %.2f-%.2f x %.2f-%.2f\n', ...
            min(G.ND8(:)), max(G.ND8(:)), G.NT, G.kg1(1), G.kg1(end), G.kg2(1), G.kg2(end));
    end
    fprintf('\n');
end

% ---- Monte-Carlo table ----
rm = A.RMSE1 + A.RMSE2;
T = {'RMSE_sum (mrad)', 1e3*rm; 'RMSE q1 (mrad)', 1e3*A.RMSE1; 'RMSE q2 (mrad)', 1e3*A.RMSE2; ...
     'ITAE', A.ITAE; 'Violation (%)', A.PVIOL; 'Margin max|e|/rho', A.XIMAX; ...
     'Step peak (mrad)', 1e3*A.STEP; 'Chattering', A.CHAT; 'Effort (1e3)', A.EFF/1e3; ...
     'Update rate (%)', A.TRIG; 'Saturated (%)', A.SAT};
fprintf('%-20s', 'Metric'); fprintf('%-18s', names{:}); fprintf('\n');
for i = 1:size(T,1)
    fprintf('%-20s', T{i,1});
    for c = 1:numel(names), fprintf('%7.3f +- %-7.3f', mean(T{i,2}(:,c)), std(T{i,2}(:,c))); end
    fprintf('\n');
end

% ---- comparisons with the proposed controller (from unrounded means) ----
m = mean(rm); it = mean(A.ITAE); ch = mean(A.CHAT); tr = mean(A.TRIG); ef = mean(A.EFF);
fprintf('\nRelative to the proposed controller (x/proposed - 1; negative = lower than proposed)\n');
fprintf('%-18s %9s %9s %9s %9s %13s %10s\n', '', 'RMSE', 'ITAE', 'chatter', 'effort', 'prop. lower', 'p (RMSE)');
p = zeros(1,numel(names)-1);
for c = 2:numel(names)
    ok = isfinite(rm(:,1)) & isfinite(rm(:,c));
    if sum(ok) >= 5, p(c-1) = signrank(rm(ok,1), rm(ok,c)); else, p(c-1) = NaN; end
    fprintf('%-18s %+8.1f%% %+8.1f%% %+8.1f%% %+8.1f%% %9d/%d %10.2e\n', names{c}, 100*(m(c)/m(1)-1), ...
        100*(it(c)/it(1)-1), 100*(ch(c)/ch(1)-1), 100*(ef(c)/ef(1)-1), sum(rm(:,1) < rm(:,c)), MC, p(c-1));
end
q = [names(2:end); num2cell(100*(1-m(1)./m(2:end)))];
fprintf('Proposed RMSE lower than x by (1 - proposed/x): '); fprintf('%s %.1f%%  ', q{:}); fprintf('\n');
fprintf('Most accurate baseline: %s; least: %s\n', names{find(m(2:6)==min(m(2:6)))+1}, names{find(m(2:6)==max(m(2:6)))+1});
fprintf('Update-rate reduction vs ET-PPC: %.1f %%\n', 100*(1-tr(1)/tr(6)));
fprintf('Largest Bonferroni-corrected p (5 baselines): %.2e\n', 5*max(p(1:5)));
fprintf('Trials with violation>0: '); fprintf('%d ', sum(A.PVIOL>0)); fprintf('\n');
fprintf('Trials with saturation>0: '); fprintf('%d ', sum(A.SAT>0)); fprintf('\n');
fprintf('Max saturated samples in a trial: '); fprintf('%.0f ', round(max(A.SAT)/100*N)); fprintf('\n');
fprintf('Max margin per controller: '); fprintf('%.3f ', max(A.XIMAX)); fprintf('\n');
fprintf('Bonferroni level 0.05/5 = %.3f\n', 0.05/5);
if isfield(A,'KTRIG')
    fprintf('Stiffness guard: guard-only events %.3f +- %.3f %% of events (%.3f %% of samples); max drift %.3f N m/rad\n', ...
        mean(A.KTRIG(:,1)), std(A.KTRIG(:,1)), mean(A.KTRIG(:,1).*A.TRIG(:,1)/100), max(A.KDRIFT(:,1)));
end
if isfield(R,'AX')
    X = R.AX; rx = X.RMSE1 + X.RMSE2;
    fprintf('\nPID+AW with the proposed trigger: RMSE %.2f +- %.2f mrad (%+.1f %% vs proposed), update rate %.1f %%,\n', ...
        1e3*mean(rx), 1e3*std(rx), 100*(mean(rx)/m(1)-1), mean(X.TRIG));
    fprintf('  chattering %.0f, saturated trials %d (max %.0f samples), violation trials %d, margin %.3f (max %.3f),\n', ...
        mean(X.CHAT), sum(X.SAT>0), round(max(X.SAT)/100*N), sum(X.PVIOL>0), mean(X.XIMAX), max(X.XIMAX));
    fprintf('  proposed lower in %d/%d trials, p = %.2e; RMSE vs PID+AW (time-triggered): %+.1f %%\n', ...
        sum(rm(:,1) < rx), MC, signrank(rm(:,1), rx), 100*(mean(rx)/m(2)-1));
end

% ---- threshold sweep ----
fprintf('\nSweep  P-abs [rate rmse]:\n'); disp(W.SW.Pabs);
fprintf('Sweep  P-rel:\n'); disp(W.SW.Prel); fprintf('Sweep  E-rel:\n'); disp(W.SW.Erel);
if isfield(W.SW,'Dabs'), fprintf('Sweep  PID-abs:\n'); disp(W.SW.Dabs); end

% ---- funnel sweep ----
fprintf('Funnel sweep violation (rows rho):\n'); disp([F.rho_grid(:) F.FV]);
fprintf('Funnel sweep median RMSE:\n'); disp([F.rho_grid(:) F.FR]);
if isfield(F,'FS')
    fprintf('Funnel sweep saturated samples (%%):\n'); disp([F.rho_grid(:) F.FS]);
    fprintf('Funnel sweep: trials that left the funnel:\n'); disp([F.rho_grid(:) F.FN]);
    fprintf('Funnel sweep: of these, saturated before the first violation:\n'); disp([F.rho_grid(:) F.FB]);
end
if isfield(F,'FD')
    fprintf('Funnel sweep columns: %s\n', strjoin(F.swnames, ' | '));
    fprintf('Funnel sweep: trials that lost stability (max|e| > 1 rad):\n'); disp([F.rho_grid(:) F.FD]);
    fprintf('Funnel sweep: trials that left the widened funnel:\n'); disp([F.rho_grid(:) F.FW]);
    fprintf('Funnel sweep: largest widening (mrad):\n'); disp([F.rho_grid(:) 1e3*F.FE]);
end

% ---- robustness test (protocol fixed in advance) ----
if exist(fullfile(RES,'robust_results.mat'),'file')
    B = load(fullfile(RES,'robust_results.mat'));
    fprintf('\nRobustness test, %d trials per condition; columns: %s\n', B.NT, strjoin(B.runs(:,3)', ' | '));
    for ic = 1:size(B.conds,1)
        fprintf('  %-15s left funnel %s | diverged %s\n', B.conds{ic,1}, mat2str(B.RB.LEFT(ic,:)), mat2str(B.RB.DIV(ic,:)));
        fprintf('  %-15s RMSE [mrad] %s\n', '', mat2str(round(1e3*B.RB.RMSE(ic,:),1)));
    end
    fprintf('  widening (proposed): max [mrad] %s, left widened funnel %s\n', mat2str(round(1e3*B.RB.ETAMAX(:,1)',1)), ...
        mat2str(B.RB.LEFTW(:,1)'));
end

% ---- critical funnel width ----
if exist(fullfile(RES,'critical_width.mat'),'file')
    C = load(fullfile(RES,'critical_width.mat'));
    fprintf('\nCritical width: predicted narrowest final width and trials outside the funnel (of %d) per width\n', C.NT);
    fprintf('  widths %s\n', mat2str(C.rg));
    for i = 1:size(C.cfgs,1)
        fprintf('  %-28s pred %.4f  unstable below rho_c: %d  %s\n', C.cfgs{i,1}, C.PRED(i), C.MONO(i), mat2str(C.OUT(i,:)));
    end
end

% typical-trial statistics: run FJ_PPC_ETC_v2 with FIGS_ONLY=1 VERIFY=1
end
