%==========================================================================
% FJ_PPC_ETC_v2.m  --  Revision 1 simulation for
% "Adaptive Prescribed-Performance Backstepping Control with Event-Triggered
%  Actuation for Flexible-Joint Manipulators under Payload Variation"
%
% Proposed controller (Section 3 of the revised paper):
%  * Step 1: alpha = dqd + zeta - K1*R^-1*eps, d(alpha)/dt computed exactly
%  * Step 2: tau* = Mh*dalpha + Ch*alpha + Gh + Bh*dq - Lam*R*eps - kappa*Mh*z
%  * payload law  dmp = Proj(-gam*Yp'*z - sig*mp), Yp = M1*dalpha + C1*alpha + G1
%  * stiffness law dK = Proj(Gam_K*diag(delta*)*z - sig*(K-K0)), delta* = K^-1 tau*
%  * event trigger on the set-point tau*: ||tau*_k - tau*|| >= d1 + d2*exp(-d3 t),
%    plus a guard on the drift of the transmitted stiffness estimate,
%    max|Khat - Khat_k| >= dK (needed in the proof; rarely the only cause of an event)
%  * joint-drive servo with a 2nd-order command filter on the deflection
%    (replaces steps 3-4 of conventional flexible-joint backstepping)
%
% Evaluation:
%  * the SAME drive servo, 4 ms actuator lag and noise for every controller
%  * the gains of every controller are tuned with one protocol: the closed-loop
%    bandwidth is scaled by a factor kappa (each gain times kappa^n, n = its
%    order in 1/s), and kappa is chosen on 10 tuning trials not used elsewhere
%    (function tune_gains; the chosen factors are stored in S.kappa)
%  * 50 Monte-Carlo trials, ablation (no adaptation), PID+AW with the proposed
%    trigger, threshold sweep, funnel-width sweep; paired Wilcoxon tests
%
% Run:  FJ_PPC_ETC_v2   (env MC_TRIALS, SWEEP_TRIALS override the trial counts;
%       QUICK=1 skips sweeps and figures; FIGS_ONLY=1 redraws the figures
%       from the saved results in ./results; GAIN_TUNING=1 repeats the choice
%       of the bandwidth factors; figures go to ./figures, or to the folder
%       given by env FIGDIR)
%==========================================================================
function FJ_PPC_ETC_v2()
close all; clc;
here = fileparts(mfilename('fullpath')); if isempty(here), here = pwd; end
FIGDIR = getenv('FIGDIR'); if isempty(FIGDIR), FIGDIR = fullfile(here,'figures'); end
RESDIR = fullfile(here,'results');
if ~exist(FIGDIR,'dir'), mkdir(FIGDIR); end
if ~exist(RESDIR,'dir'), mkdir(RESDIR); end
MC = str2double(getenv('MC_TRIALS')); if isnan(MC), MC = 50; end
NSWEEP = str2double(getenv('SWEEP_TRIALS')); if isnan(NSWEEP), NSWEEP = 10; end

S = setup();
names = {'Proposed','PID+AW','SMC','BS','NFTSMC','ET-PPC','Prop. (no adapt.)'};
nC = numel(names);
if strcmp(getenv('GAIN_TUNING'),'1')   % repeat the choice of the bandwidth factors
    tune_gains(S, names, RESDIR, FIGDIR); return
end
if strcmp(getenv('FIGS_ONLY'),'1')     % redraw figures from saved results
    R1 = load(fullfile(RESDIR,'mc_results.mat'));   A = R1.A;
    R2 = load(fullfile(RESDIR,'sweep_results.mat')); SW = R2.SW;
    R3 = load(fullfile(RESDIR,'funnel_sweep.mat'));
    TR = make_trial(S, MC); L = cell(1,nC);
    for c = 1:nC, L{c} = sim_ctrl(c, S, TR, struct()); end
    if ~isfield(R3,'FS'), R3.FS = NaN(size(R3.FV)); end   % results saved before FS was recorded
    make_figures(S, L, TR, A, names, SW, FIGDIR, R3.rho_grid, R3.FV, R3.FR, R3.FS);
    if exist(fullfile(RESDIR,'gain_tuning.mat'),'file')
        draw_gaintuning(load(fullfile(RESDIR,'gain_tuning.mat')), names, FIGDIR);
    end
    fprintf('Figures redrawn in %s\n', FIGDIR);
    if strcmp(getenv('VERIFY'),'1'), typical_trial_stats(S, L, TR, names); end
    return
end
fprintf('PPC-BS-ET revision run: %d trials, %d controllers\n', MC, nC);

%% ---------------- Monte-Carlo campaign ----------------
CT = str2num(getenv('CTRLS')); if isempty(CT), CT = 1:nC; end %#ok<ST2NM>
R = cell(MC,1);
parfor tr = 1:MC
    TR = make_trial(S, tr);
    L = cell(1,nC);
    for c = CT, L{c} = sim_ctrl(c, S, TR, struct()); end
    for c = setdiff(1:nC, CT), L{c} = L{CT(1)}; end
    Lx = sim_ctrl(2, S, TR, struct('trig','abs'));     % PID+AW with the proposed trigger
    R{tr} = struct('M', metrics(S, L, TR), 'MX', metrics(S, {Lx}, TR), 'L', {L}, 'TR', TR);
    fprintf('  trial %2d done\n', tr);
end
fn = fieldnames(R{1}.M);
for f = 1:numel(fn)
    A.(fn{f})  = cell2mat(cellfun(@(r) r.M.(fn{f}),  R, 'UniformOutput', false));
    AX.(fn{f}) = cell2mat(cellfun(@(r) r.MX.(fn{f}), R, 'UniformOutput', false));
end
Lsave = R{end}.L; TRsave = R{end}.TR;
save(fullfile(RESDIR,'mc_results.mat'), 'A', 'AX', 'names', 'S', '-v7.3');

if strcmp(getenv('QUICK'),'1')
    Ld = R{1}.L{CT(1)}; Ld = rmfield(Ld,'X'); Ld.x = R{1}.L{CT(1)}.X; save(fullfile(RESDIR,'debug_L.mat'),'Ld','S');
    report(A, AX, S, names, MC, [], [], [], RESDIR); return
end

%% ---------------- trigger-rate / accuracy sweep ----------------
% P-abs : proposed law, time-varying absolute threshold (delta1 swept)
% P-rel : proposed law, relative threshold of ET-PPC   (eps0 swept)
% E-rel : ET-PPC law,  relative threshold              (eps0 swept)
% D-abs : PID+AW law,  time-varying absolute threshold (delta1 swept)
d1_grid   = [0.3 0.6 1.0 1.5 2.5 4.0];
eps0_grid = [0.05 0.15 0.3 0.6 1.0 1.6];
SW = struct('Pabs',zeros(numel(d1_grid),2),'Prel',zeros(numel(eps0_grid),2),'Erel',zeros(numel(eps0_grid),2), ...
            'Dabs',zeros(numel(d1_grid),2));
for g = 1:numel(d1_grid)
    tmpA = zeros(NSWEEP,2); tmpB = tmpA; tmpC = tmpA; tmpD = tmpA;
    d1g = d1_grid(g); e0g = eps0_grid(g);
    parfor tr = 1:NSWEEP
        TR = make_trial(S, 1000+tr);
        La = sim_ctrl(1, S, TR, struct('d1', d1g));
        Lb = sim_ctrl(1, S, TR, struct('trig','rel','et_eps0', e0g));
        Lc = sim_ctrl(6, S, TR, struct('et_eps0', e0g));
        Ld = sim_ctrl(2, S, TR, struct('trig','abs','d1', d1g));
        tmpA(tr,:) = [100*mean(La.trig), rmse_sum(La)];
        tmpB(tr,:) = [100*mean(Lb.trig), rmse_sum(Lb)];
        tmpC(tr,:) = [100*mean(Lc.trig), rmse_sum(Lc)];
        tmpD(tr,:) = [100*mean(Ld.trig), rmse_sum(Ld)];
    end
    SW.Pabs(g,:) = mean(tmpA,1); SW.Prel(g,:) = mean(tmpB,1); SW.Erel(g,:) = mean(tmpC,1);
    SW.Dabs(g,:) = mean(tmpD,1);
end
save(fullfile(RESDIR,'sweep_results.mat'), 'SW', 'd1_grid', 'eps0_grid');

%% ---------------- funnel-width sweep (feasibility limits) ----------------
% FV: mean % of samples outside the funnel; FR: median RMSE sum; FS: mean % of
% saturated samples (actuator-feasibility condition violated); FN: trials that
% left the funnel; FB: of these, trials in which the actuator saturated before
% the first funnel violation.
rho_grid = [0.04 0.05 0.06 0.08 0.10 0.12];
FV = zeros(numel(rho_grid), nC); FR = FV; FS = FV; FN = FV; FB = FV;
for g = 1:numel(rho_grid)
    Sg = set_funnel(S, rho_grid(g)*[1;1]);
    pv = zeros(NSWEEP, nC); rr = pv; ps = pv; nv = pv; sb = pv;
    parfor tr = 1:NSWEEP
        TR = make_trial(Sg, 2000+tr); row = zeros(1,nC); rrow = row; srow = row; vrow = row; brow = row;
        for c = 1:nC
            Lc = sim_ctrl(c, Sg, TR, struct());
            v = abs(Lc.e) >= Sg.RHO1; row(c) = 100*mean(v(:)); rrow(c) = rmse_sum(Lc);
            srow(c) = 100*mean(Lc.sat);
            iv = find(any(v,1),1); is = find(Lc.sat,1);
            vrow(c) = ~isempty(iv); brow(c) = ~isempty(iv) && ~isempty(is) && is < iv;
        end
        pv(tr,:) = row; rr(tr,:) = rrow; ps(tr,:) = srow; nv(tr,:) = vrow; sb(tr,:) = brow;
    end
    FV(g,:) = mean(pv,1); FR(g,:) = median(rr,1); FS(g,:) = mean(ps,1);
    FN(g,:) = sum(nv,1); FB(g,:) = sum(sb,1);
    fprintf('  funnel sweep rho_inf=%.2f done\n', rho_grid(g));
end
save(fullfile(RESDIR,'funnel_sweep.mat'), 'FV', 'FR', 'FS', 'FN', 'FB', 'rho_grid', 'names');

%% ---------------- report ----------------
report(A, AX, S, names, MC, SW, d1_grid, eps0_grid, RESDIR);
fid = fopen(fullfile(RESDIR,'summary.txt'),'a');
fprintf(fid,'\nFunnel sweep: mean violation %% (rows rho_inf, cols controllers)\n');
for g = 1:numel(rho_grid), fprintf(fid,'%5.2f ',rho_grid(g)); fprintf(fid,'%9.3f',FV(g,:)); fprintf(fid,'\n'); end
fprintf(fid,'Median RMSE sum (rad)\n');
for g = 1:numel(rho_grid), fprintf(fid,'%5.2f ',rho_grid(g)); fprintf(fid,'%9.4f',FR(g,:)); fprintf(fid,'\n'); end
fprintf(fid,'Mean saturated samples %%\n');
for g = 1:numel(rho_grid), fprintf(fid,'%5.2f ',rho_grid(g)); fprintf(fid,'%9.3f',FS(g,:)); fprintf(fid,'\n'); end
fprintf(fid,'Trials that left the funnel / of these, saturated before the first violation (of %d)\n', NSWEEP);
for g = 1:numel(rho_grid)
    fprintf(fid,'%5.2f ',rho_grid(g)); fprintf(fid,'%6d/%-3d',[FN(g,:); FB(g,:)]); fprintf(fid,'\n');
end
fclose(fid);

%% ---------------- figures ----------------
make_figures(S, Lsave, TRsave, A, names, SW, FIGDIR, rho_grid, FV, FR, FS);
fprintf('Done. Figures in %s, results in %s\n', FIGDIR, RESDIR);
end

%==========================================================================
%                              LOCAL FUNCTIONS
%==========================================================================
function S = setup()
    S.Ts = 1e-3; S.T = 12; S.t = 0:S.Ts:S.T; S.N = numel(S.t);
    P = struct('m1',1.5,'m2',1.2,'l1',0.50,'lc1',0.25,'lc2',0.22,'I1',0.12,'I2',0.10, ...
        'Jm1',0.50,'Jm2',0.40,'K1',300,'K2',280,'g_',9.81, ...
        'b1',0.80,'b2',0.70,'bm1',0.50,'bm2',0.40);
    S.P = P; S.K0 = [P.K1;P.K2]; S.Jm = [P.Jm1;P.Jm2]; S.Bm = [P.bm1;P.bm2]; S.B0 = [P.b1;P.b2];
    % reference (smooth start-up blend)
    tb = 0.8; t = S.t; s = min(t/tb,1);
    phi = 10*s.^3-15*s.^4+6*s.^5; dphi = (30*s.^2-60*s.^3+30*s.^4)/tb.*(t<tb);
    ddphi = (60*s-180*s.^2+120*s.^3)/tb^2.*(t<tb);
    f1 = 0.6*sin(1.5*t)+0.3*sin(0.9*t);  df1 = 0.9*cos(1.5*t)+0.27*cos(0.9*t);
    ddf1 = -1.35*sin(1.5*t)-0.243*sin(0.9*t);
    f2 = 0.5*cos(1.2*t)+0.25*sin(1.8*t); df2 = -0.6*sin(1.2*t)+0.45*cos(1.8*t);
    ddf2 = -0.72*cos(1.2*t)-0.81*sin(1.8*t);
    S.QD   = [phi.*f1; phi.*f2];
    S.DQD  = [dphi.*f1+phi.*df1; dphi.*f2+phi.*df2];
    S.DDQD = [ddphi.*f1+2*dphi.*df1+phi.*ddf1; ddphi.*f2+2*dphi.*df2+phi.*ddf2];
    S.mp_nom = @(tk) 0.8*(tk>=3&tk<7)+1.5*(tk>=7&tk<10)+1.1*(tk>=10);
    S.steps = [3 7 10];
    % performance function (link-position funnel)
    S.rho0 = [0.5;0.5]; S.rhoi = [0.08;0.08]; S.ell = [1.0;1.0];
    % proposed controller
    S.k1 = [6;6]; S.kap2 = 20; S.lam = [0.2;0.2];
    S.gam_m = 0.5; S.Gam_K = [3e3;3e3]; S.sig = 0.05;
    S.mp_lo = 0; S.mp_hi = 2.0; S.K_lo = 0.9*S.K0; S.K_hi = 1.1*S.K0;
    % motor servo (shared by all controllers)
    S.kp = 400; S.kv = 40; S.wf = 60;
    % trigger and actuator
    S.d1 = 1.2; S.d2 = 2.0; S.d3 = 0.5; S.et_sig = 0.05; S.et_eps0 = 0.3;
    S.dK = 1.0;                              % stiffness-drift guard of the trigger [N m/rad]
    S.umax = 60; S.tau_lp = 0.004;
    % baselines: laws and base gains of the first version of the study
    S.Kp = diag([70,65]); S.Ki = diag([12,10]); S.Kd = diag([18,15]); S.ei_max = 3.0;
    S.c_smc = [14;12]; S.Ks_smc = [5;5]; S.phi_smc = 0.02;
    S.k1_bs = [10;8]; S.k2_bs = [11;9];
    S.alpha_ft = 5/3; S.c1_ft = [10;9]; S.c2_ft = [3.5;3]; S.Kr_ft = [10;8]; S.phi_ft = 0.03;
    S.K1p = [6;6]; S.K2p = [10;10]; S.kd_p = 6.0;
    % bandwidth factors chosen by the tuning protocol (GAIN_TUNING=1 repeats the
    % choice); the gains used are the base gains scaled by scale_gains().
    % Order: Proposed, PID+AW, SMC, BS, NFTSMC, ET-PPC, ablation (= Proposed)
    S.kappa = 2.^[0 0.75 0.25 0.5 -0.25 1 0];
    % sensing
    S.qn = 0.005; S.thn = 0.0005; S.vqn = 0.002; S.vthn = 0.0005; S.lp_v = 0.60;
    S.dist_amp = 2.0; S.dist_freqs = [2 5 8]; S.dist_phases = [0 pi/3 pi/6];
    % optional overrides for tuning: env TUNE="field=[v1;v2]|field=v"
    S = apply_overrides(S);
    S.kappa(7) = S.kappa(1);                 % the ablation keeps the gains of the proposed controller
    S = set_funnel(S, S.rhoi);
end

function S = scale_gains(S, c, k)
    % Scale the closed-loop bandwidth of controller c by k: every gain is
    % multiplied by k^n, where n is its order in 1/s (velocity gains k,
    % position gains k^2, integral gains k^3); boundary layers keep the same
    % relative width. The damping of the error dynamics is unchanged.
    switch c
        case {1,7}, S.k1 = k*S.k1; S.kap2 = k*S.kap2; S.lam = k^2*S.lam;
        case 2,     S.Kd = k*S.Kd; S.Kp = k^2*S.Kp; S.Ki = k^3*S.Ki;
        case 3,     S.c_smc = k*S.c_smc; S.Ks_smc = k^2*S.Ks_smc; S.phi_smc = k*S.phi_smc;
        case 4,     S.k1_bs = k*S.k1_bs; S.k2_bs = k*S.k2_bs;
        case 5,     S.c1_ft = k^S.alpha_ft*S.c1_ft; S.Kr_ft = k^2*S.Kr_ft; S.phi_ft = k^S.alpha_ft*S.phi_ft;
        case 6,     S.K1p = k*S.K1p; S.K2p = k*S.K2p; S.kd_p = k*S.kd_p;
    end
end

function tune_gains(S, names, RESDIR, FIGDIR)
    % Tuning protocol. The bandwidth factor of each controller is scanned on 10
    % tuning trials (seeds 3001..3010, used nowhere else). The chosen factor
    % minimises the mean RMSE_sum among the factors for which no trial
    % diverged, left the funnel or saturated the actuator. If no factor avoids
    % saturation, the saturation condition is dropped for that controller.
    kgrid = 2.^(-1:0.25:1.5); NT = 10; nc = 6; nk = numel(kgrid);
    [cc, jj, tt] = ndgrid(1:nc, 1:nk, 1:NT); cc = cc(:); jj = jj(:); tt = tt(:);
    Q = zeros(numel(cc), 5);
    parfor q = 1:numel(cc)
        Sq = S; Sq.kappa(cc(q)) = kgrid(jj(q));
        TR = make_trial(Sq, 3000+tt(q)); L = sim_ctrl(cc(q), Sq, TR, struct());
        dv = ~all(isfinite(L.e(:))) || max(abs(L.e(:))) > 1;
        vi = any(any(abs(L.e) >= Sq.RHO1));
        Q(q,:) = [rmse_sum(L), 100*mean(L.sat), vi, dv, 100*mean(L.trig)];
    end
    RM = zeros(nc,nk); SM = RM; NV = RM; ND = RM; TG = RM;
    for c = 1:nc
        for j = 1:nk
            m = Q(cc==c & jj==j, :);
            RM(c,j) = mean(m(:,1)); SM(c,j) = max(m(:,2)); NV(c,j) = sum(m(:,3));
            ND(c,j) = sum(m(:,4)); TG(c,j) = mean(m(:,5));
        end
    end
    sel = zeros(1,nc); dropped = false(1,nc);
    for c = 1:nc
        ok = NV(c,:)==0 & ND(c,:)==0;
        if any(ok & SM(c,:)==0), ok = ok & SM(c,:)==0; else, dropped(c) = true; end
        r = RM(c,:); r(~ok) = Inf; [~, sel(c)] = min(r);
    end
    save(fullfile(RESDIR,'gain_tuning.mat'), 'kgrid','RM','SM','NV','ND','TG','sel','dropped','NT');
    fid = fopen(fullfile(RESDIR,'gain_tuning.txt'),'w');
    o2(fid, 'Gain tuning: %d trials per factor (seeds 3001-%d); * = selected\n', NT, 3000+NT);
    for c = 1:nc
        o2(fid, '\n%s\n  kappa   RMSEsum[mrad]  max sat[%%]  left funnel  diverged  updates[%%]\n', names{c});
        for j = 1:nk
            mk = ' '; if j==sel(c), mk = '*'; end
            o2(fid, ' %s%6.3f  %12.2f  %10.3f    %4d/%-4d  %4d/%-4d  %8.1f\n', mk, kgrid(j), ...
                1e3*RM(c,j), SM(c,j), NV(c,j), NT, ND(c,j), NT, TG(c,j));
        end
        if dropped(c), o2(fid, '  (no factor avoided saturation: saturation condition dropped)\n'); end
    end
    if any(abs(kgrid(sel) - S.kappa(1:nc)) > 1e-9)
        o2(fid, '\nWARNING: the selected factors differ from S.kappa in setup()\n');
    else
        o2(fid, '\nThe selected factors equal S.kappa in setup().\n');
    end
    fclose(fid);
    draw_gaintuning(load(fullfile(RESDIR,'gain_tuning.mat')), names, FIGDIR);
end

function draw_gaintuning(G, names, FIGDIR)
    % RMSE_sum versus bandwidth factor on the tuning trials. Settings that
    % diverged or left the funnel are not drawn; open markers: the actuator
    % saturated; ring: selected factor.
    set(groot,'defaultAxesFontSize',8,'defaultTextFontSize',8,'defaultLineLineWidth',1.1, ...
        'defaultAxesFontName','Helvetica','defaultLegendFontSize',8,'defaultAxesTickDir','out');
    col = [0.00 0.27 0.70; 0.80 0.10 0.10; 0.05 0.55 0.25; 0.85 0.45 0.00; 0.45 0.20 0.75; 0.00 0.60 0.70];
    ls = {'-','--','-.',':','--','-.'}; mk = {'o','s','^','d','v','p'};
    f = newfig(8.4, 8.4); hold on; box on; grid on;
    k = G.kgrid;
    for c = 1:6
        ok = G.NV(c,:)==0 & G.ND(c,:)==0;
        y = 1e3*G.RM(c,:); y(~ok) = NaN;
        plot(k, y, 'Color', col(c,:), 'LineStyle', ls{c}, 'HandleVisibility', 'off');
        fz = ok & G.SM(c,:)==0; os = ok & G.SM(c,:)>0;
        plot(k(fz), y(fz), mk{c}, 'Color', col(c,:), 'MarkerFaceColor', col(c,:), 'MarkerSize', 4.5, 'HandleVisibility', 'off');
        plot(k(os), y(os), mk{c}, 'Color', col(c,:), 'MarkerFaceColor', 'w', 'MarkerSize', 4.5, 'HandleVisibility', 'off');
        plot(k(G.sel(c)), y(G.sel(c)), 'ko', 'MarkerSize', 10, 'LineWidth', 1.1, 'HandleVisibility', 'off');
        plot(NaN, NaN, 'Color', col(c,:), 'LineStyle', ls{c}, 'Marker', mk{c}, 'MarkerFaceColor', col(c,:), ...
            'MarkerSize', 4.5, 'DisplayName', names{c});
    end
    set(gca, 'XScale', 'log', 'XTick', k(1:2:end), 'XTickLabel', compose('%.2f', k(1:2:end)), ...
        'XMinorTick', 'off', 'XMinorGrid', 'off');
    xlim([k(1)/1.06 k(end)*1.06]); ylim([10 50]);
    xlabel('Bandwidth factor \kappa'); ylabel('RMSE_{sum} (mrad)');
    legend('Location', 'northoutside', 'NumColumns', 3, 'Box', 'off');
    savefig_png(f, fullfile(FIGDIR, 'fig_gaintuning.png'));
end

function S = set_funnel(S, rhoi)
    t = S.t; S.rhoi = rhoi;
    S.RHO1   = (S.rho0-S.rhoi).*exp(-S.ell.*t)+S.rhoi;
    S.DRHO1  = -S.ell.*(S.rho0-S.rhoi).*exp(-S.ell.*t);
    S.DDRHO1 = S.ell.^2.*(S.rho0-S.rhoi).*exp(-S.ell.*t);
end

function S = apply_overrides(S)
    tu = getenv('TUNE'); if isempty(tu), return; end
    for kv = strsplit(tu,'|')
        if isempty(strtrim(kv{1})), continue; end
        p = strsplit(kv{1},'='); S.(strtrim(p{1})) = eval(p{2});
    end
end

function TR = make_trial(S, seed)
    rs = RandStream('mt19937ar','Seed',seed+100);
    P = S.P; Pt = P;
    Pt.m1 = P.m1*(1+0.08*(2*rand(rs)-1)); Pt.m2 = P.m2*(1+0.10*(2*rand(rs)-1));
    Pt.K1 = P.K1*(1+0.08*(2*rand(rs)-1)); Pt.K2 = P.K2*(1+0.08*(2*rand(rs)-1));
    Pt.b1 = P.b1*(1+0.15*(2*rand(rs)-1)); Pt.b2 = P.b2*(1+0.15*(2*rand(rs)-1));
    damp = S.dist_amp*(0.7+0.6*rand(rs)); ph = S.dist_phases+0.5*(2*rand(rs,1,3)-1);
    pl = 1+0.12*(2*rand(rs)-1);
    TR.Pt = Pt; TR.pl = pl;
    TR.MP = pl*S.mp_nom(S.t);
    TR.TD = zeros(2,S.N);
    for i = 1:3, TR.TD = TR.TD + (damp/3)*sin(2*pi*S.dist_freqs(i)*S.t+ph(i)).*[1;1]; end
    TR.x0 = [0.08;-0.08;0;0;0.08;-0.08;0;0]+0.02*(2*rand(rs,8,1)-1);
    TR.x0(5:6) = TR.x0(1:2);                 % motors start aligned with links
    TR.NQ  = S.qn*randn(rs,2,S.N);  TR.NVQ  = S.vqn*randn(rs,2,S.N);
    TR.NTH = S.thn*randn(rs,2,S.N); TR.NVTH = S.vthn*randn(rs,2,S.N);
end

function L = sim_ctrl(c, S, TR, opt)
    % opt: overrides d1 / trig ('abs'|'rel') / et_eps0 for the sweep
    S = scale_gains(S, c, S.kappa(c));           % gains of the tuning protocol
    d1 = S.d1; if isfield(opt,'d1'), d1 = opt.d1; end
    eps0 = S.et_eps0; if isfield(opt,'et_eps0'), eps0 = opt.et_eps0; end
    trig = 'none';
    if c==1 || c==7, trig = 'abs'; end
    if c==6, trig = 'rel'; end
    if isfield(opt,'trig'), trig = opt.trig; end
    if ~isempty(getenv('FORCE_TRIG')), trig = getenv('FORCE_TRIG'); end
    N = S.N; Ts = S.Ts; P = S.P; Pt = TR.Pt;
    X = zeros(8,N); X(:,1) = TR.x0;
    L.e = zeros(2,N); L.ua = zeros(2,N); L.uc = zeros(2,N);
    L.eps1 = zeros(2,N); L.epsz = zeros(2,N); L.xi1 = zeros(2,N);
    L.mph = zeros(1,N); L.Kh = zeros(2,N); L.trig = false(1,N); L.sat = false(1,N);
    L.inner = zeros(1,N); L.kdrift = zeros(1,N); L.trigK = false(1,N);
    vqf = TR.x0(3:4); uf = zeros(2,1); th_h = zeros(2,1); aq_h = zeros(2,1); K_h = S.K0;
    df = zeros(2,1); dfd = zeros(2,1);
    mph = 0; Kh = S.K0; ei = zeros(2,1);
    for k = 1:N-1
        tk = S.t(k); x = X(:,k); first = (k==1);
        qd = S.QD(:,k); dqd = S.DQD(:,k); ddqd = S.DDQD(:,k);
        qm = x(1:2)+TR.NQ(:,k); dqm = x(3:4)+TR.NVQ(:,k);
        thm = x(5:6)+TR.NTH(:,k); dthm = x(7:8)+TR.NVTH(:,k);
        vqf = (1-S.lp_v)*vqf + S.lp_v*dqm; dq = vqf;
        e = qm-qd; de = dq-dqd; r1 = S.RHO1(:,k); dr1 = S.DRHO1(:,k);
        m2u = P.m2; Ku = S.K0; custom = false;
        switch c
            case {1,7}   % ---- proposed: PPC backstepping at torque level (Slotine-Li form) ----
                xi1 = clampxi(e./r1); eps1 = atanh(xi1); R1 = 1./(r1.*(1-xi1.^2));
                zeta1 = xi1.*dr1; gx = (1-xi1.^2).*eps1;           % R^{-1} eps = rho*g(xi)
                alpha = dqd + zeta1 - S.k1.*r1.*gx;                % virtual velocity (7)
                dxi1 = (de - zeta1)./r1;                           % exact derivative of alpha
                dalpha = ddqd + dxi1.*dr1 + xi1.*S.DDRHO1(:,k) ...
                         - S.k1.*(dr1.*gx + r1.*(1-2*xi1.*eps1).*dxi1);
                z = dq - alpha;                                    % velocity error (9)
                [Mh,Ch,Gh] = robot_dynamics(qm,dq,P.m1,P.m2+mph,P);
                tau_fb = -S.lam.*R1.*eps1 - S.kap2*(Mh*z);         % feedback torque, K2 = kap2*Mhat
                tau_s = Mh*dalpha + Ch*alpha + Gh + S.B0.*dq + tau_fb;   % tau* (10)
                a_q = dalpha + Mh\tau_fb;
                if c==1                                            % adaptation (11)
                    Yp = payload_reg(qm,dq,dalpha,alpha,P);
                    mph = mph + Ts*(-S.gam_m*(Yp.'*z) - S.sig*mph);
                    mph = min(max(mph,S.mp_lo),S.mp_hi);
                    Kh = Kh + Ts*(S.Gam_K.*(tau_s./Kh).*z - S.sig*(Kh-S.K0));
                    Kh = min(max(Kh,S.K_lo),S.K_hi);
                end
                Ku = Kh; custom = true;
                L.eps1(:,k) = eps1; L.epsz(:,k) = z;
            case 2       % ---- PID + anti-windup ----
                ei = max(-S.ei_max,min(S.ei_max,ei+e*Ts));
                a_ff = ddqd-(S.Kp*e+S.Kd*de+S.Ki*ei);
            case 3       % ---- boundary-layer SMC ----
                s = de+S.c_smc.*e; a_ff = ddqd-S.c_smc.*de-S.Ks_smc.*tanh(s/S.phi_smc);
            case 4       % ---- backstepping ----
                z1 = e; z2 = de+S.k1_bs.*z1; a_ff = ddqd-S.k1_bs.*de-z1-S.k2_bs.*z2;
            case 5       % ---- NFTSMC ----
                s = S.c1_ft.*e+S.c2_ft.*(abs(de).^S.alpha_ft.*sign(de));
                eq = -(S.c1_ft./(S.c2_ft*S.alpha_ft)).*(abs(de).^(2-S.alpha_ft).*sign(de));
                a_ff = ddqd+eq-S.Kr_ft.*tanh(s/S.phi_ft);
            case 6       % ---- ET-PPC (standard PPC backstepping, nominal model) ----
                xi6 = clampxi(e./r1); eps6 = atanh(xi6); R6 = 1./(r1.*(1-xi6.^2));
                alpha6 = dqd + xi6.*dr1 - (S.K1p.*eps6)./R6; z6 = dq-alpha6;
                a_ff = ddqd - R6.*eps6 - S.K2p.*z6 - S.kd_p*de;
                L.eps1(:,k) = eps6;
        end
        % ---- central controller output: spring-torque set-point ----
        if ~custom
            [M,C,G] = robot_dynamics(qm,dq,P.m1,m2u,P);
            tau_s = M*a_ff + C*dq + G + S.B0.*dq;        % desired spring torque tau*
            a_q = a_ff;                                  % link-acceleration command
        end
        % ---- event trigger on the controller-to-joint-drive channel ----
        kd = max(abs(Ku-K_h)); L.kdrift(k) = kd; fireK = kd >= S.dK;   % stiffness-drift guard
        switch trig
            case 'abs', fireT = norm(th_h-tau_s) >= d1 + S.d2*exp(-S.d3*tk);
            case 'rel', fireT = norm(th_h-tau_s) >= S.et_sig*norm(tau_s) + eps0;
            otherwise,  fireT = true;
        end
        fire = first || fireT || fireK;
        L.trigK(k) = fireK && ~fireT && ~first;                 % event caused by the guard only
        if fire, th_h = tau_s; aq_h = a_q; K_h = Ku; L.trig(k) = true; end
        % ---- local joint-drive servo (runs every sample on local sensors) ----
        dstar = th_h./K_h; thstar = qm + dstar;          % desired deflection / motor angle
        if first, df = dstar; dfd = zeros(2,1); end
        dfdd = S.wf^2*(dstar-df) - 2*S.wf*dfd;           % 2nd-order command filter
        u = K_h.*(thm-qm) + S.Bm.*dthm + S.Jm.*(aq_h + dfdd - S.kp*(thm-thstar) - S.kv*(dthm-dq-dfd));
        df = df + Ts*dfd; dfd = dfd + Ts*dfdd;
        L.inner(k) = norm(thm-thstar);
        % ---- saturation and actuator ----
        uc = min(S.umax,max(-S.umax,u)); L.sat(k) = any(abs(u)>S.umax);
        uf = uf + (Ts/S.tau_lp)*(uc-uf);
        L.uc(:,k) = uc; L.ua(:,k) = uf; L.mph(k) = mph; L.Kh(:,k) = Kh;
        L.e(:,k) = x(1:2)-qd; L.xi1(:,k) = L.e(:,k)./r1;
        X(:,k+1) = rk4_flex(x, uf, Ts, Pt, TR.MP(k), TR.TD(:,k));
    end
    L.e(:,N) = X(1:2,N)-S.QD(:,N); L.xi1(:,N) = L.e(:,N)./S.RHO1(:,N);
    L.ua(:,N) = L.ua(:,N-1); L.uc(:,N) = L.uc(:,N-1); L.mph(N) = mph; L.Kh(:,N) = Kh;
    L.eps1(:,N) = L.eps1(:,N-1); L.epsz(:,N) = L.epsz(:,N-1); L.inner(N) = L.inner(N-1);
    L.X = X;
end

function M = metrics(S, L, TR)
    t = S.t; Ts = S.Ts; nC = numel(L);
    z = zeros(1,nC);
    M = struct('RMSE1',z,'RMSE2',z,'MAXE1',z,'MAXE2',z,'CHAT',z,'PVIOL',z,'PVIOLT',z, ...
        'ITAE',z,'EFF',z,'STEP',z,'TRIG',z,'MIET',z,'SAT',z,'XIMAX',z,'INNER',z, ...
        'KDRIFT',z,'KTRIG',z);
    wstep = false(size(t)); for s = S.steps, wstep = wstep | (t>=s & t<s+0.6); end
    for c = 1:nC
        E = L{c}.e; U = L{c}.ua;
        M.RMSE1(c) = sqrt(mean(E(1,:).^2)); M.RMSE2(c) = sqrt(mean(E(2,:).^2));
        M.MAXE1(c) = max(abs(E(1,:))); M.MAXE2(c) = max(abs(E(2,:)));
        du = diff(U,1,2)/Ts; M.CHAT(c) = sqrt(mean(du(1,:).^2)+mean(du(2,:).^2));
        M.ITAE(c) = trapz(t, t.*(abs(E(1,:))+abs(E(2,:))));
        v = abs(E) >= S.RHO1;  M.PVIOL(c) = 100*mean(v(:));
        vt = v(:,wstep);       M.PVIOLT(c) = 100*mean(vt(:));
        M.EFF(c) = trapz(t, sum(U.^2,1));
        en = sqrt(sum(E.^2,1)); pk = zeros(1,3);
        for j = 1:3
            i0 = find(t>=S.steps(j),1); i1 = find(t>=S.steps(j)+0.5,1);
            pk(j) = max(en(i0:i1)) - mean(en(i0-200:i0-1));
        end
        M.STEP(c) = mean(pk);
        ev = find(L{c}.trig); M.TRIG(c) = 100*mean(L{c}.trig);
        if numel(ev) > 1, M.MIET(c) = min(diff(ev))*Ts; else, M.MIET(c) = NaN; end
        M.SAT(c) = 100*mean(L{c}.sat);
        M.XIMAX(c) = max(abs(L{c}.xi1(:)));
        M.INNER(c) = max(L{c}.inner(t>0.5));
        M.KDRIFT(c) = max(L{c}.kdrift);                       % largest drift of Khat between events
        M.KTRIG(c) = 100*sum(L{c}.trigK)/max(1,sum(L{c}.trig)); % % of events due to the guard only
    end
end

function r = rmse_sum(L), r = sqrt(mean(L.e(1,:).^2)) + sqrt(mean(L.e(2,:).^2)); end
function x = clampxi(x), x = max(-1+1e-9, min(1-1e-9, x)); end

function [M,C,G] = robot_dynamics(q,dq,m1,m2,P)
    c2 = cos(q(2)); s2 = sin(q(2));
    M11 = m1*P.lc1^2+P.I1+m2*(P.l1^2+P.lc2^2+2*P.l1*P.lc2*c2)+P.I2;
    M12 = m2*(P.lc2^2+P.l1*P.lc2*c2)+P.I2; M22 = m2*P.lc2^2+P.I2;
    M = [M11 M12; M12 M22]; h = -m2*P.l1*P.lc2*s2;
    C = [h*dq(2), h*(dq(1)+dq(2)); -h*dq(1), 0];
    G = [(m1*P.lc1+m2*P.l1)*P.g_*cos(q(1))+m2*P.lc2*P.g_*cos(q(1)+q(2)); m2*P.lc2*P.g_*cos(q(1)+q(2))];
end

function Y = payload_reg(q,dq,acc,vel,P)
    % payload regressor, Appendix (A5):  Y = M1(q) acc + C1(q,dq) vel + G1(q)
    c2 = cos(q(2)); s2 = sin(q(2));
    M1 = [P.l1^2+P.lc2^2+2*P.l1*P.lc2*c2, P.lc2^2+P.l1*P.lc2*c2; P.lc2^2+P.l1*P.lc2*c2, P.lc2^2];
    h = -P.l1*P.lc2*s2; C1 = [h*dq(2), h*(dq(1)+dq(2)); -h*dq(1), 0];
    G1 = [P.l1*P.g_*cos(q(1))+P.lc2*P.g_*cos(q(1)+q(2)); P.lc2*P.g_*cos(q(1)+q(2))];
    Y = M1*acc + C1*vel + G1;
end

function xn = rk4_flex(x,u,Ts,P,mp,td)
    f = @(xx) fdyn(xx,u,P,mp,td);
    k1 = f(x); k2 = f(x+Ts/2*k1); k3 = f(x+Ts/2*k2); k4 = f(x+Ts*k3);
    xn = x + (Ts/6)*(k1+2*k2+2*k3+k4);
end

function dx = fdyn(x,u,P,mp,td)
    q = x(1:2); dq = x(3:4); th = x(5:6); dth = x(7:8);
    [M,C,G] = robot_dynamics(q,dq,P.m1,P.m2+mp,P);
    ts = [P.K1*(th(1)-q(1)); P.K2*(th(2)-q(2))];
    ddq = M\(ts - C*dq - G - [P.b1*dq(1); P.b2*dq(2)] + td);
    ddth = (u - ts - [P.bm1*dth(1); P.bm2*dth(2)])./[P.Jm1; P.Jm2];
    dx = [dq; ddq; dth; ddth];
end

function report(A, AX, S, names, MC, SW, d1_grid, eps0_grid, RESDIR)
    fid = fopen(fullfile(RESDIR,'summary.txt'),'w');
    rows = {'RMSE1','RMSE q1 [rad]'; 'RMSE2','RMSE q2 [rad]'; 'MAXE1','Max err q1 [rad]';
        'MAXE2','Max err q2 [rad]'; 'CHAT','Chattering [Nm/s]'; 'ITAE','ITAE';
        'EFF','Effort [N2m2s]'; 'PVIOL','PPC viol [%]'; 'PVIOLT','PPC viol steps [%]';
        'STEP','Step peak [rad]'; 'TRIG','Trigger rate [%]'; 'MIET','MIET [s]';
        'SAT','Saturated [%]'; 'XIMAX','max|e|/rho'; 'INNER','max|th-th*| [rad]';
        'KDRIFT','max|Kh-Kh_k| [Nm/rad]'; 'KTRIG','Guard-only [% events]'};
    o2(fid, 'MC trials: %d\n%-22s', MC, 'Metric'); o2(fid, '%-20s', names{:}); o2(fid, '\n');
    for i = 1:size(rows,1)
        X = A.(rows{i,1}); o2(fid, '%-22s', rows{i,2});
        for c = 1:numel(names), o2(fid, '%9.4f+-%-9.4f', mean(X(:,c),'omitnan'), std(X(:,c),'omitnan')); end
        o2(fid, '\n');
    end
    rs = A.RMSE1 + A.RMSE2; o2(fid, '%-22s', 'RMSE sum [rad]');
    for c = 1:numel(names), o2(fid, '%9.4f+-%-9.4f', mean(rs(:,c)), std(rs(:,c))); end
    o2(fid, '\n\nWilcoxon signed-rank (paired), Proposed vs others:\n');
    for c = 2:numel(names)
        p1 = sr(A.PVIOL(:,1),A.PVIOL(:,c)); p2 = sr(rs(:,1),rs(:,c)); p3 = sr(A.CHAT(:,1),A.CHAT(:,c));
        o2(fid, '  vs %-18s PPCviol p=%.2e   RMSEsum p=%.2e (proposed lower in %2d/%d)   chatter p=%.2e\n', ...
            names{c}, p1, p2, sum(rs(:,1) < rs(:,c)), MC, p3);
    end
    rx = AX.RMSE1 + AX.RMSE2;
    o2(fid, '\nPID+AW with the proposed trigger: RMSE sum %.4f+-%.4f rad, update rate %.2f %%, saturated %.4f %%,\n', ...
        mean(rx), std(rx), mean(AX.TRIG), mean(AX.SAT));
    o2(fid, '  PPC viol %.4f %%, chattering %.1f, max|e|/rho %.3f; proposed lower in %d/%d trials, p=%.2e\n', ...
        mean(AX.PVIOL), mean(AX.CHAT), mean(AX.XIMAX), sum(rs(:,1) < rx), MC, sr(rs(:,1), rx));
    o2(fid, '\nGains used (base gains of the first version, bandwidth factor kappa; joint 1, joint 2):\n');
    for c = 1:6
        Sc = scale_gains(S, c, S.kappa(c)); v = @(x) sprintf('%.4g/%.4g', x(1), x(2));
        switch c
            case 1, g = sprintf('k1=%s kap2=%.4g lam=%s', v(Sc.k1), Sc.kap2, v(Sc.lam));
            case 2, g = sprintf('KP=%s KD=%s KI=%s', v(diag(Sc.Kp)), v(diag(Sc.Kd)), v(diag(Sc.Ki)));
            case 3, g = sprintf('c=%s ks=%s phi=%.4g', v(Sc.c_smc), v(Sc.Ks_smc), Sc.phi_smc);
            case 4, g = sprintf('k1=%s k2=%s', v(Sc.k1_bs), v(Sc.k2_bs));
            case 5, g = sprintf('c1=%s c2=%s kr=%s phi=%.4g', v(Sc.c1_ft), v(Sc.c2_ft), v(Sc.Kr_ft), Sc.phi_ft);
            case 6, g = sprintf('K1=%s K2=%s kd=%.4g', v(Sc.K1p), v(Sc.K2p), Sc.kd_p);
        end
        o2(fid, '  %-10s kappa=%.4f  %s\n', names{c}, S.kappa(c), g);
    end
    if isempty(SW), fclose(fid); return; end
    o2(fid, '\nSweep (mean over trials): [trigger rate %%, RMSE sum rad]\n');
    for g = 1:numel(d1_grid)
        o2(fid, '  d1=%.2f  P-abs [%.1f %.4f]  PID-abs [%.1f %.4f] | eps0=%.2f  P-rel [%.1f %.4f]  E-rel [%.1f %.4f]\n', ...
            d1_grid(g), SW.Pabs(g,:), SW.Dabs(g,:), eps0_grid(g), SW.Prel(g,:), SW.Erel(g,:));
    end
    fclose(fid);
end

function o2(fid, varargin)
    fprintf(varargin{:}); fprintf(fid, varargin{:});
end

function p = sr(a,b)
    d = a-b; if all(abs(d) < 1e-12), p = 1; else, p = signrank(a,b); end
end

function make_figures(S, L, TR, A, names, SW, FIGDIR, rho_grid, FV, FR, FS)
    set(groot,'defaultAxesFontSize',8,'defaultTextFontSize',8,'defaultLineLineWidth',1.1, ...
        'defaultAxesFontName','Helvetica','defaultLegendFontSize',8,'defaultAxesTickDir','out');
    % one colour + line style per controller (readable in greyscale)
    col = [0.00 0.27 0.70; 0.80 0.10 0.10; 0.05 0.55 0.25; 0.85 0.45 0.00; ...
           0.45 0.20 0.75; 0.00 0.60 0.70; 0.35 0.35 0.35];
    ls  = {'-','--','-.',':','--','-.',':'};
    lw  = [1.6 1.0 1.0 1.2 1.0 1.2 1.0];
    t = S.t; xl = [0 S.T]; W2 = 17.0; W1 = 8.4;   % cm: full and single column
    vl = @() arrayfun(@(s) xline(s,':','Color',[.6 .6 .6],'HandleVisibility','off'), S.steps, 'UniformOutput', false);
    sh = [1 2 3 6];                                % controllers shown in time plots
    P = @(c) {'Color',col(c,:),'LineStyle',ls{c},'LineWidth',lw(c),'DisplayName',names{c}};

    % --- tracking and funnel (2x2, one shared legend above the panels) ---
    f = newfig(W2, 12);
    tl = tiledlayout(f,2,2,'TileSpacing','compact','Padding','compact');
    for j = 1:2
        nexttile(tl); hold on; box on; grid on;
        plot(t,S.QD(j,:),'-','LineWidth',2.4,'Color',[.72 .72 .72],'DisplayName','Reference q_d');
        for c = sh, a = P(c); plot(t,L{c}.X(j,:),a{:}); end
        if j==1, plot(NaN,NaN,'k-','LineWidth',1.4,'DisplayName','Funnel \pm\rho'); end
        vl(); xlim(xl); xlabel('Time (s)'); ylabel(sprintf('q_%d (rad)',j));
        title(sprintf('(%s) Joint %d position',char('a'+j-1),j),'FontWeight','normal');
        if j==1, lg = legend('NumColumns',6,'Box','off'); lg.Layout.Tile = 'north'; end
    end
    for j = 1:2
        nexttile(tl); hold on; box on; grid on;
        plot(t, S.RHO1(j,:),'k-','LineWidth',1.4,'HandleVisibility','off');
        plot(t,-S.RHO1(j,:),'k-','LineWidth',1.4,'HandleVisibility','off');
        for c = sh, a = P(c); plot(t,L{c}.e(j,:),a{:}); end
        vl(); xlim(xl); ylim([-0.2 0.2]); xlabel('Time (s)'); ylabel(sprintf('e_%d (rad)',j));
        title(sprintf('(%s) Joint %d tracking error and funnel',char('c'+j-1),j),'FontWeight','normal');
    end
    savefig_png(f, fullfile(FIGDIR,'fig_tracking.png'));

    % --- applied torque and spectrum ---
    f = newfig(W2, 6.4);
    tl = tiledlayout(f,1,3,'TileSpacing','compact','Padding','compact');
    iz = t>=5 & t<=6; ct = [1 3 5];
    for j = 1:2
        nexttile(tl); hold on; box on; grid on;
        for c = ct, a = P(c); plot(t(iz),L{c}.ua(j,iz),a{:}); end
        xlabel('Time (s)'); ylabel(sprintf('u_%d (N m)',j));
        title(sprintf('(%s) Motor torque, joint %d',char('a'+j-1),j),'FontWeight','normal');
        if j==1, lg = legend('NumColumns',3,'Box','off'); lg.Layout.Tile = 'north'; end
    end
    nexttile(tl); hold on; box on; grid on; nf = 2^nextpow2(S.N);
    for c = ct
        U = fft(L{c}.ua(1,:)-mean(L{c}.ua(1,:)),nf); fr = (0:nf/2-1)/(nf*S.Ts);
        mg = smoothdata(2*abs(U(1:nf/2))/nf,'movmean',31);
        plot(fr(2:end),mg(2:end),'Color',col(c,:),'LineStyle',ls{c},'LineWidth',1.3,'DisplayName',names{c});
    end
    set(gca,'YScale','log'); xlim([0 100]); xlabel('Frequency (Hz)'); ylabel('|FFT(u_1)| (N m), smoothed');
    title('(c) Torque spectrum, joint 1','FontWeight','normal');
    savefig_png(f, fullfile(FIGDIR,'fig_torque.png'));

    % --- estimates and inter-event times ---
    f = newfig(W2, 6.6);
    tl = tiledlayout(f,1,3,'TileSpacing','compact','Padding','compact');
    nexttile(tl); hold on; box on; grid on;
    stairs(t,TR.MP,'k--','LineWidth',1.3,'DisplayName','true m_p');
    plot(t,L{1}.mph,'Color',col(1,:),'LineWidth',1.6,'DisplayName','estimate');
    xlim(xl); ylim([-0.1 S.mp_hi+0.1]); xlabel('Time (s)'); ylabel('Payload (kg)');
    legend('Location','northoutside','Orientation','horizontal','Box','off');
    title('(a) Payload estimate','FontWeight','normal');
    nexttile(tl); hold on; box on; grid on;
    Ktrue = [TR.Pt.K1; TR.Pt.K2];
    for j = 1:2
        plot(t,L{1}.Kh(j,:),'Color',col(j,:),'LineStyle',ls{j},'LineWidth',1.4,'DisplayName',sprintf('joint %d',j));
        yline(Ktrue(j),':','Color',col(j,:),'LineWidth',1.2,'HandleVisibility','off');
    end
    xlim(xl); xlabel('Time (s)'); ylabel('Stiffness (N m/rad)');
    legend('Location','northoutside','Orientation','horizontal','Box','off');
    title('(b) Stiffness estimates','FontWeight','normal');
    nexttile(tl); hold on; box on; grid on;
    ev = find(L{1}.trig); iet = diff(ev)*S.Ts*1e3;
    histogram(iet,'BinWidth',1,'FaceColor',[.35 .35 .35],'EdgeColor','none');
    xlim([0 max(30,prctile(iet,99))]); xlabel('Inter-event time (ms)'); ylabel('Count');
    title('(c) Inter-event times','FontWeight','normal');
    savefig_png(f, fullfile(FIGDIR,'fig_adapt.png'));

    % --- guarantees: normalised error, velocity error, servo error ---
    f = newfig(W2, 6.6);
    tl = tiledlayout(f,1,3,'TileSpacing','compact','Padding','compact');
    nexttile(tl); hold on; box on; grid on;
    for j = [2 1], plot(t,L{1}.xi1(j,:),'Color',col(j,:),'LineWidth',0.8,'DisplayName',sprintf('joint %d',j)); end
    yline(1,'k-','LineWidth',1.4,'HandleVisibility','off'); yline(-1,'k-','LineWidth',1.4,'HandleVisibility','off');
    vl(); xlim(xl); ylim([-1.1 1.1]); xlabel('Time (s)'); ylabel('e_i/\rho_i');
    legend('Location','northoutside','Orientation','horizontal','Box','off');
    title('(a) Normalized error','FontWeight','normal');
    nexttile(tl); hold on; box on; grid on;
    for j = [2 1], plot(t,L{1}.epsz(j,:),'Color',col(j,:),'LineWidth',0.6,'DisplayName',sprintf('joint %d',j)); end
    vl(); xlim(xl); xlabel('Time (s)'); ylabel('z_i (rad/s)');
    legend('Location','northoutside','Orientation','horizontal','Box','off');
    title('(b) Velocity error z','FontWeight','normal');
    nexttile(tl); hold on; box on; grid on;
    plot(t,L{1}.inner*1e3,'Color',col(1,:),'LineWidth',0.6);
    vl(); xlim(xl); xlabel('Time (s)'); ylabel('||\theta-\theta^*|| (mrad)');
    title('(c) Drive-servo error','FontWeight','normal');
    savefig_png(f, fullfile(FIGDIR,'fig_guarantee.png'));

    % --- Monte-Carlo box charts ---
    f = newfig(W2, 10);
    tl = tiledlayout(f,2,3,'TileSpacing','compact','Padding','compact');
    lab = {'Prop.','PID','SMC','BS','NFTSMC','ET-PPC'};
    short = reordercats(categorical(lab), lab);
    mm = {A.RMSE1+A.RMSE2,'(a) RMSE_{sum} (rad)'; A.CHAT,'(b) Chattering (N m/s)';
          A.PVIOL,'(c) Funnel violation (%)'; A.ITAE,'(d) ITAE (rad s^2)';
          A.EFF/1e3,'(e) Effort (10^3 N^2m^2s)'; A.STEP*1e3,'(f) Step peak (mrad)'};
    for i = 1:6
        nexttile(tl); hold on; box on; grid on;
        for c = 1:6
            boxchart(repmat(short(c),size(mm{i,1},1),1), mm{i,1}(:,c), ...
                'BoxFaceColor',col(c,:),'MarkerColor',col(c,:),'MarkerStyle','.');
        end
        title(mm{i,2},'FontWeight','normal'); set(gca,'XTickLabelRotation',30);
    end
    savefig_png(f, fullfile(FIGDIR,'fig_montecarlo.png'));

    % --- trigger-rate / accuracy trade-off (diverged settings marked separately) ---
    f = newfig(W1, 7.5); hold on; box on; grid on;
    cv = {SW.Pabs, SW.Prel, SW.Erel};
    st = {{'-o','Color',col(1,:),'MarkerFaceColor',col(1,:),'LineWidth',1.4,'DisplayName','Proposed, decaying threshold'}, ...
          {'--s','Color',col(7,:),'DisplayName','Proposed, relative threshold'}, ...
          {'-.^','Color',col(6,:),'MarkerFaceColor',col(6,:),'DisplayName','ET-PPC, relative threshold'}};
    if isfield(SW,'Dabs')
        cv{end+1} = SW.Dabs;
        st{end+1} = {':d','Color',col(2,:),'MarkerFaceColor','w','LineWidth',1.3,'DisplayName','PID+AW, decaying threshold'};
    end
    xo = [];
    for i = 1:numel(cv)
        ok = cv{i}(:,2) < 0.1; plot(cv{i}(ok,1), 1e3*cv{i}(ok,2), st{i}{:});
        xo = [xo; cv{i}(~ok,1)]; %#ok<AGROW>
    end
    if ~isempty(xo)                 % settings in which some trials diverged
        plot(xo, 47*ones(size(xo)), 'kx','MarkerSize',9,'LineWidth',1.5,'DisplayName','off scale (mean RMSE > 100 mrad)');
    end
    ylim([15 50]);
    xlabel('Set-point update rate (%)'); ylabel('RMSE_{sum} (mrad)');
    legend('Location','northoutside','NumColumns',1,'Box','off');
    savefig_png(f, fullfile(FIGDIR,'fig_tradeoff.png'));

    % --- funnel-width sweep: annotated grids (no overlapping curves) ---
    f = newfig(W2, 7.2);
    tl = tiledlayout(f,1,3,'TileSpacing','compact','Padding','compact');
    lab7 = {'Proposed','PID+AW','SMC','BS','NFTSMC','ET-PPC','No adapt.'};
    D = {FV.', '(a) Funnel violation (%)', '%.1f'; 1e3*FR.', '(b) Median RMSE_{sum} (mrad)', '%.0f'; ...
         FS.', '(c) Saturated samples (%)', '%.1f'};
    for i = 1:3
        ax = nexttile(tl); M = D{i,1};
        imagesc(ax, log10(max(M,1e-3))); colormap(ax, flipud(gray(256))*0.7+0.3);
        lo = log10(max(min(M(:)),1e-3)); hi = log10(max(M(:))); if hi <= lo, hi = lo + 1; end
        caxis(ax, [lo hi]);
        for r = 1:size(M,1)
            for c = 1:size(M,2)
                v = M(r,c); s = sprintf(D{i,3}, v);
                if i~=2 && v==0, s = '0'; elseif i~=2 && v < 0.05, s = '<0.1'; end
                if i~=2, bad = v > 0; else, bad = v > 100; end
                fw = 'normal'; if bad, fw = 'bold'; end
                tc = 'k'; if (log10(max(v,1e-3))-lo)/(hi-lo) > 0.5, tc = 'w'; end
                text(ax, c, r, s, 'HorizontalAlignment','center','FontSize',7.5,'FontWeight',fw,'Color',tc);
            end
        end
        set(ax,'XTick',1:numel(rho_grid),'XTickLabel',compose('%.2f',rho_grid), ...
            'YTick',1:7,'YTickLabel',lab7,'TickLength',[0 0]);
        xlabel(ax,'Funnel width \rho_\infty (rad)'); title(ax, D{i,2},'FontWeight','normal');
        if i>1, set(ax,'YTickLabel',[]); end
        ic = find(abs(rho_grid - S.rhoi(1)) < 1e-9, 1);   % outline the main-study funnel width
        if ~isempty(ic)
            rectangle(ax,'Position',[ic-0.46 0.54 0.92 size(M,1)-0.08],'EdgeColor','k','LineWidth',1.1);
        end
    end
    savefig_png(f, fullfile(FIGDIR,'fig_funnelsweep.png'));
end

function typical_trial_stats(S, L, TR, names)
    % numbers quoted in the text about the typical trial shown in the figures
    t = S.t; P = L{1};
    fprintf('\nTypical trial: update rate %.1f %%\n', 100*mean(P.trig));
    ev = find(P.trig); iet = diff(ev)*S.Ts*1e3;
    fprintf('Inter-event (ms): min %.0f, median %.0f, P(1-5ms) %.1f %%, P(>20ms) %.2f %%, max %.0f\n', ...
        min(iet), median(iet), 100*mean(iet>=1 & iet<=5), 100*mean(iet>20), max(iet));
    fprintf('Servo error (mrad, t>0.5s): median %.1f, 95th pct %.1f, max %.1f, P(<30) %.1f %%\n', ...
        1e3*median(P.inner(t>0.5)), 1e3*prctile(P.inner(t>0.5),95), 1e3*max(P.inner(t>0.5)), 100*mean(P.inner(t>0.5)<0.03));
    fprintf('Max |xi| proposed (t>0): %.3f\n', max(abs(P.xi1(:))));
    for s = S.steps
        i0 = find(t>=s,1); m0 = TR.MP(i0-1); m1 = TR.MP(i0+10);
        for dtv = [2 3]
            i1 = find(t>=s+dtv,1);
            fprintf('Payload step at %g s (%.2f->%.2f kg): estimate covers %.0f %% after %g s\n', ...
                s, m0, m1, 100*(P.mph(i1)-P.mph(i0-1))/(m1-m0), dtv);
        end
    end
    fprintf('Final Khat: %.1f %.1f ; lower bounds %.1f %.1f ; true K %.1f %.1f\n', ...
        P.Kh(1,end), P.Kh(2,end), S.K_lo(1), S.K_lo(2), TR.Pt.K1, TR.Pt.K2);
    E = L{3}.e; v = abs(E) >= S.RHO1; iv = find(any(v,1));
    if ~isempty(iv), fprintf('SMC violations in typical trial: %d samples, t in [%.2f, %.2f] s\n', numel(iv), t(iv(1)), t(iv(end)));
    else, fprintf('SMC: no violation in typical trial\n'); end
    for c = 1:numel(names), fprintf('%-18s sat %.2f %%  maxmargin %.3f\n', names{c}, 100*mean(L{c}.sat), max(abs(L{c}.xi1(:)))); end
end

function f = newfig(wcm, hcm)
    f = figure('Units','centimeters','Position',[2 2 wcm hcm],'Color','w', ...
        'PaperUnits','centimeters','PaperPosition',[0 0 wcm hcm],'PaperSize',[wcm hcm]);
end

function savefig_png(f, fname)
    drawnow; print(f, fname, '-dpng', '-r400'); close(f);
end
