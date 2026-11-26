% verify_numbers.m -- recompute every number quoted in the manuscript from
% the saved results (results/*.mat) and the typical trial used in the figures.
function verify_numbers()
here = fileparts(mfilename('fullpath')); RES = fullfile(here,'results');
R = load(fullfile(RES,'mc_results.mat')); A = R.A; S = R.S; names = R.names;
W = load(fullfile(RES,'sweep_results.mat')); F = load(fullfile(RES,'funnel_sweep.mat'));
MC = size(A.RMSE1,1);
fprintf('Trials: %d, rho_inf = %.3f\n\n', MC, S.rhoi(1));

% ---- Monte-Carlo table ----
rm = A.RMSE1 + A.RMSE2;
T = {'RMSE_sum (mrad)', 1e3*rm; 'ITAE', A.ITAE; 'Violation (%)', A.PVIOL; ...
     'Margin max|e|/rho', A.XIMAX; 'Step peak (mrad)', 1e3*A.STEP; 'Chattering', A.CHAT; ...
     'Effort (1e3)', A.EFF/1e3; 'Update rate (%)', A.TRIG; 'Saturated (%)', A.SAT};
fprintf('%-20s', 'Metric'); fprintf('%-18s', names{:}); fprintf('\n');
for i = 1:size(T,1)
    fprintf('%-20s', T{i,1});
    for c = 1:numel(names), fprintf('%7.3f +- %-7.3f', mean(T{i,2}(:,c)), std(T{i,2}(:,c))); end
    fprintf('\n');
end

% ---- percentages quoted in the text ----
m = mean(rm); it = mean(A.ITAE); ch = mean(A.CHAT); tr = mean(A.TRIG); ef = mean(A.EFF);
fprintf('\nRMSE reduction vs ET-PPC  : %.1f %%\n', 100*(1-m(1)/m(6)));
fprintf('RMSE reduction vs NFTSMC  : %.1f %%\n', 100*(1-m(1)/m(5)));
fprintf('RMSE: best baseline is %s\n', names{find(m(2:6)==min(m(2:6)))+1});
fprintf('ITAE ratio vs ET-PPC/NFTSMC: %.2f / %.2f\n', it(1)/it(6), it(1)/it(5));
fprintf('Update-rate reduction vs ET-PPC: %.1f %%\n', 100*(1-tr(1)/tr(6)));
fprintf('Chattering reduction vs SMC/NFTSMC/ET-PPC: %.1f / %.1f / %.1f %%\n', ...
    100*(1-ch(1)/ch(3)), 100*(1-ch(1)/ch(5)), 100*(1-ch(1)/ch(6)));
fprintf('No-adapt RMSE increase: %.1f %%\n', 100*(m(7)/m(1)-1));
fprintf('PID/BS RMSE relative to proposed: %.2f / %.2f\n', m(2)/m(1), m(4)/m(1));
fprintf('Effort below proposed, PID+AW/BS/ET-PPC: %.1f / %.1f / %.1f %%\n', ...
    100*(1-ef(2)/ef(1)), 100*(1-ef(4)/ef(1)), 100*(1-ef(6)/ef(1)));
fprintf('Trials with violation>0: '); fprintf('%d ', sum(A.PVIOL>0)); fprintf('\n');
fprintf('Max margin per controller: '); fprintf('%.3f ', max(A.XIMAX)); fprintf('\n');
p = zeros(1,6); for c = 2:7, p(c-1) = signrank(rm(:,1), rm(:,c)); end
fprintf('Wilcoxon p (RMSE) vs others: '); fprintf('%.1e ', p); fprintf('\n');
fprintf('Largest Bonferroni-corrected p (5 baselines): %.2e\n', 5*max(p(1:5)));
if isfield(A,'KTRIG')
    fprintf('Stiffness guard: guard-only events %.3f +- %.3f %% of events (%.3f %% of samples); max drift %.3f N m/rad\n', ...
        mean(A.KTRIG(:,1)), std(A.KTRIG(:,1)), mean(A.KTRIG(:,1).*A.TRIG(:,1)/100), max(A.KDRIFT(:,1)));
end

% ---- threshold sweep ----
fprintf('\nSweep  P-abs [rate rmse]:\n'); disp(W.SW.Pabs);
fprintf('Sweep  P-rel:\n'); disp(W.SW.Prel); fprintf('Sweep  E-rel:\n'); disp(W.SW.Erel);

% ---- funnel sweep ----
fprintf('Funnel sweep violation (rows rho):\n'); disp([F.rho_grid(:) F.FV]);
fprintf('Funnel sweep median RMSE:\n'); disp([F.rho_grid(:) F.FR]);
if isfield(F,'FS')
    fprintf('Funnel sweep saturated samples (%%):\n'); disp([F.rho_grid(:) F.FS]);
    fprintf('Funnel sweep: trials that left the funnel:\n'); disp([F.rho_grid(:) F.FN]);
    fprintf('Funnel sweep: of these, saturated before the first violation:\n'); disp([F.rho_grid(:) F.FB]);
end

% typical-trial statistics: run FJ_PPC_ETC_v2 with FIGS_ONLY=1 VERIFY=1
end
