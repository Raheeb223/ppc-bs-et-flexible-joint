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
%  * widening funnel (Theorem 3): rho_a = rho + eta, eta grows with the
%    torque excess reported by a saturated drive and shrinks back afterwards;
%    without saturation it is exactly zero
%
% Evaluation:
%  * the SAME drive servo, 4 ms actuator lag and noise for every controller
%  * the gains of every controller are tuned with one protocol: the closed-loop
%    bandwidth is scaled by a factor kappa (each gain times kappa^n, n = its
%    order in 1/s), and kappa is chosen on 10 tuning trials not used elsewhere
%    (function tune_gains; the chosen factors are stored in S.kappa)
%  * baselines: PID+AW, SMC, BS, NFTSMC, ET-PPC and the model-free PPC of
%    Psomopoulou et al. (2015), link side, with the shared drive servo
%  * 50 Monte-Carlo trials, ablation (no adaptation), PID+AW with the proposed
%    trigger, threshold sweep, funnel-width sweep; paired Wilcoxon tests
%  * robustness test fixed in advance (results/robustness_protocol.md) and
%    critical funnel width: linearization (Proposition 1) vs. simulation
%
% Run:  FJ_PPC_ETC_v2   (env MC_TRIALS, SWEEP_TRIALS override the trial counts;
%       QUICK=1 skips sweeps and figures; FIGS_ONLY=1 redraws the figures
%       from the saved results in ./results; GAIN_TUNING=1 repeats the choice
%       of the bandwidth factors; ROBUST=1 runs the robustness test; CRITW=1
%       runs the critical-width study; figures go to ./figures, or to the
%       folder given by env FIGDIR)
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
names = {'Proposed','PID+AW','SMC','BS','NFTSMC','ET-PPC','Prop. (no adapt.)','MF-PPC'};
nC = numel(names);
if strcmp(getenv('GAIN_TUNING'),'1')   % repeat the choice of the bandwidth factors
    tune_gains(S, names, RESDIR, FIGDIR); return
end
if strcmp(getenv('ROBUST'),'1')        % robustness test (protocol: results/robustness_protocol.md)
    robustness_test(S, RESDIR); return
end
if strcmp(getenv('DIST'),'1')          % disturbance stress test (protocol: results/disturbance_protocol.md)
    disturbance_test(S, RESDIR); return
end
if strcmp(getenv('DESIGN'),'1')        % drive specification -> narrowest funnel (Proposition 1)
    design_table(S, RESDIR); paired_stats(RESDIR); return
end
if strcmp(getenv('SENS'),'1')          % k_p and threshold sensitivity (protocol: results/sensitivity_fidelity_protocol.md)
    sensitivity_test(S, RESDIR); return
end
if strcmp(getenv('FIDEL'),'1')         % network delay and quantization (same protocol)
    fidelity_test(S, RESDIR); return
end
if strcmp(getenv('LONGSAT'),'1')       % long-horizon saturation test (protocol: results/longsat_protocol.md)
    longsat_test(S, RESDIR); return
end
if strcmp(getenv('SERVOPF'),'1')       % servo P-term on the filtered deflection
    servo_pf_test(S, RESDIR); return
end
if strcmp(getenv('MFORIG'),'1')        % MF-PPC under the conditions of its original paper
    mf_original(S, RESDIR); return
end
if strcmp(getenv('CRITW3'),'1')        % critical width with the measurement model (velocity filter, ZOH)
    critical_width3(S, RESDIR); return
end
if strcmp(getenv('CERTDIAG'),'1')      % diagnostics of the LPV certificate
    cert_diag(S); return
end
if strcmp(getenv('TUNE2D'),'1')        % two-factor gain tuning (protocol: results/tuning2d_protocol.md)
    tune2d(S, names, RESDIR); return
end
if strcmp(getenv('CERT'),'1')          % LPV certificate for the gains of the study (common quadratic Lyapunov function)
    lpv_certificate(S, RESDIR); return
end
if strcmp(getenv('FALLBACK'),'1')      % switch to PID+AW when the widening reaches its bound (protocol: results/fallback_protocol.md)
    fallback_test(S, RESDIR); return
end
if ~isempty(getenv('CRITW4'))          % four further configurations: CRITW4=pred, then CRITW4=grid (protocol: results/critical_width4_protocol.md)
    critical_width4(S, RESDIR, getenv('CRITW4')); return
end
if ~isempty(getenv('CRITW2'))          % refined critical width: CRITW2=pred, then CRITW2=grid
    critical_width2(S, RESDIR, getenv('CRITW2')); return
end
if strcmp(getenv('CRITW'),'1')         % critical funnel width: linearization vs. simulation
    critical_width(S, RESDIR, FIGDIR); return
end
if strcmp(getenv('FIGS_ONLY'),'1')     % redraw figures from saved results
    R1 = load(fullfile(RESDIR,'mc_results.mat'));   A = R1.A;
    R2 = load(fullfile(RESDIR,'sweep_results.mat')); SW = R2.SW;
    R3 = load(fullfile(RESDIR,'funnel_sweep.mat'));
    TR = make_trial(S, MC); L = cell(1,nC);
    for c = 1:nC, L{c} = sim_ctrl(c, S, TR, struct()); end
    if ~isfield(R3,'FS'), R3.FS = NaN(size(R3.FV)); end   % results saved before FS was recorded
    if isfield(R3,'swnames'), swn = R3.swnames; else, swn = names(1:7); end
    make_figures(S, L, TR, A, names, SW, FIGDIR, R3.rho_grid, R3.FV, R3.FR, R3.FS, swn);
    if exist(fullfile(RESDIR,'gain_tuning.mat'),'file')
        draw_gaintuning(load(fullfile(RESDIR,'gain_tuning.mat')), names, FIGDIR);
    end
    if exist(fullfile(RESDIR,'critical_width2.mat'),'file')
        draw_critwidth(load(fullfile(RESDIR,'critical_width2.mat')), FIGDIR);
    elseif exist(fullfile(RESDIR,'critical_width.mat'),'file')
        draw_critwidth(load(fullfile(RESDIR,'critical_width.mat')), FIGDIR);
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
SWR = sweep_runs(); nS = size(SWR,1); swnames = SWR(:,3).';
FV = zeros(numel(rho_grid), nS); FR = FV; FS = FV; FN = FV; FB = FV; FD = FV; FW = FV; FE = FV;
for g = 1:numel(rho_grid)
    Sg = set_funnel(S, rho_grid(g)*[1;1]);
    pv = zeros(NSWEEP, nS); rr = pv; ps = pv; nv = pv; sb = pv; dd = pv; ww = pv; ee = pv;
    parfor tr = 1:NSWEEP
        TR = make_trial(Sg, 2000+tr); row = zeros(1,nS); rrow = row; srow = row; vrow = row; brow = row;
        drow = row; wrow = row; erow = row;
        for c = 1:nS
            Lc = sim_ctrl(SWR{c,1}, Sg, TR, SWR{c,2});
            v = abs(Lc.e) >= Sg.RHO1; row(c) = 100*mean(v(:)); rrow(c) = rmse_sum(Lc);
            srow(c) = 100*mean(Lc.sat);
            iv = find(any(v,1),1); is = find(Lc.sat,1);
            vrow(c) = ~isempty(iv); brow(c) = ~isempty(iv) && ~isempty(is) && is < iv;
            drow(c) = ~all(isfinite(Lc.e(:))) || max(abs(Lc.e(:))) > 1;        % lost stability
            wrow(c) = drow(c) || any(any(abs(Lc.e) >= Sg.RHO1 + Lc.chi));      % left the widened funnel
            erow(c) = max(Lc.chi(:));                                         % largest widening
        end
        pv(tr,:) = row; rr(tr,:) = rrow; ps(tr,:) = srow; nv(tr,:) = vrow; sb(tr,:) = brow;
        dd(tr,:) = drow; ww(tr,:) = wrow; ee(tr,:) = erow;
    end
    FV(g,:) = mean(pv,1); FR(g,:) = median(rr,1); FS(g,:) = mean(ps,1);
    FN(g,:) = sum(nv,1); FB(g,:) = sum(sb,1); FD(g,:) = sum(dd,1); FW(g,:) = sum(ww,1);
    for c = 1:nS, ok = dd(:,c)==0; if any(ok), FE(g,c) = max(ee(ok,c)); else, FE(g,c) = NaN; end, end
    fprintf('  funnel sweep rho_inf=%.2f done\n', rho_grid(g));
end
save(fullfile(RESDIR,'funnel_sweep.mat'), 'FV', 'FR', 'FS', 'FN', 'FB', 'FD', 'FW', 'FE', 'rho_grid', 'swnames');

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
fprintf(fid,'Trials that lost stability (max|e| > 1 rad) / left the widened funnel (of %d)\n', NSWEEP);
for g = 1:numel(rho_grid)
    fprintf(fid,'%5.2f ',rho_grid(g)); fprintf(fid,'%6d/%-3d',[FD(g,:); FW(g,:)]); fprintf(fid,'\n');
end
fprintf(fid,'Largest widening of the funnel, kept trials [mrad]\n');
for g = 1:numel(rho_grid), fprintf(fid,'%5.2f ',rho_grid(g)); fprintf(fid,'%9.1f',1e3*FE(g,:)); fprintf(fid,'\n'); end
fprintf(fid,'Columns: %s\n', strjoin(swnames, ' | '));
fclose(fid);

%% ---------------- figures ----------------
make_figures(S, Lsave, TRsave, A, names, SW, FIGDIR, rho_grid, FV, FR, FS, swnames);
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
    % reference (smooth start-up blend); robustness conditions (nominal: 1)
    S.tscale = 1; S.cond_mp = 1; S.cond_K = 1;
    S = set_reference(S);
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
    S.umax = 60; S.tau_lp = 0.004; S.servo_pf = 0;   % 1: servo P-term on the filtered deflection
    % baselines: laws and base gains of the first version of the study
    S.Kp = diag([70,65]); S.Ki = diag([12,10]); S.Kd = diag([18,15]); S.ei_max = 3.0;
    S.c_smc = [14;12]; S.Ks_smc = [5;5]; S.phi_smc = 0.02;
    S.k1_bs = [10;8]; S.k2_bs = [11;9];
    S.alpha_ft = 5/3; S.c1_ft = [10;9]; S.c2_ft = [3.5;3]; S.Kr_ft = [10;8]; S.phi_ft = 0.03;
    S.K1p = [6;6]; S.K2p = [10;10]; S.kd_p = 6.0;
    % model-free PPC baseline (Psomopoulou et al., IEEE TCST 2015, Eqs. (11)-(12)):
    %   v_q = -kq (Psi_q + Psi_q^-1) eps_q,   delta_r = -kv Psi_v eps_v,
    % with eps = atanh(e/rho) and Psi = 1/(rho (1 - xi^2)); no model, no
    % feedforward. The shared drive servo replaces their motor-side levels and
    % receives delta_r as the deflection set-point. Base gains: the linearized
    % loops at the final funnel width have the bandwidths of the proposed
    % controller (k1 = 6 rad/s for the position level, kap2 = 20 rad/s for the
    % velocity level, with the inertia diagonal at q = 0).
    S.rv0_mf = [10;10]; S.rvi_mf = [5;5]; S.lv_mf = [1;1];   % velocity funnel [rad/s]
    S.kq_mf = 6./(1./S.rhoi.^2 + 1);
    Mq0 = robot_dynamics([0;0],[0;0],P.m1,P.m2,P);
    S.kv_mf = 20*S.rvi_mf.^2.*diag(Mq0)./S.K0;
    % widening funnel of the proposed controller (opt.aw = 0 gives the fixed
    % funnel): widening rate aw_b [rad/(N m s)] per N m of drive command above
    % aw_thr*umax; it shrinks back at the rate aw_a [1/s], slowed down by the
    % factor (1 - xi^2) near the boundary; the widening is at most aw_cap*rho_inf
    % (b, a and the cap were chosen on the tuning trials at rho_inf = 0.04-0.06)
    S.aw = 1; S.aw_a = 0.1; S.aw_b = 0.3; S.aw_thr = 1.0; S.aw_cap = 1; S.aw_mode = 'abs';
    % bandwidth factors chosen by the tuning protocol (GAIN_TUNING=1 repeats the
    % choice); the gains used are the base gains scaled by scale_gains().
    % Order: Proposed, PID+AW, SMC, BS, NFTSMC, ET-PPC, ablation (= Proposed),
    % model-free PPC (position level; its velocity level uses S.kappa_mf2)
    S.kappa = 2.^[0 0.75 0.25 0.5 -0.25 1 0 0];
    S.kappa_mf2 = 1;
    % sensing
    S.qn = 0.005; S.thn = 0.0005; S.vqn = 0.002; S.vthn = 0.0005; S.lp_v = 0.60;
    S.dist_amp = 2.0; S.dist_freqs = [2 5 8]; S.dist_phases = [0 pi/3 pi/6];
    % extra torque pulse on the links (disturbance stress test; 0 = off)
    S.dp_amp = 0; S.dp_dur = 0.05;
    % implementation effects (fidelity test; 0 = off): network delay of the
    % controller-to-drive packets [samples], encoder step [rad], torque-command step [N m]
    S.delay_n = 0; S.q_enc = 0; S.q_dac = 0;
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
        case 8,     S.kq_mf = k*S.kq_mf; S.kv_mf = S.kappa_mf2*S.kv_mf;   % both levels: 1/s
    end
end

function S = set_reference(S)
    % q_d(t): two sinusoids per joint with a smooth start-up blend over 0.8 s;
    % S.tscale > 1 speeds up the sinusoids (robustness test), the blend is unchanged
    tb = 0.8; t = S.t; s = min(t/tb,1); a = S.tscale; ta = a*t;
    phi = 10*s.^3-15*s.^4+6*s.^5; dphi = (30*s.^2-60*s.^3+30*s.^4)/tb.*(t<tb);
    ddphi = (60*s-180*s.^2+120*s.^3)/tb^2.*(t<tb);
    f1 = 0.6*sin(1.5*ta)+0.3*sin(0.9*ta);  df1 = a*(0.9*cos(1.5*ta)+0.27*cos(0.9*ta));
    ddf1 = a^2*(-1.35*sin(1.5*ta)-0.243*sin(0.9*ta));
    f2 = 0.5*cos(1.2*ta)+0.25*sin(1.8*ta); df2 = a*(-0.6*sin(1.2*ta)+0.45*cos(1.8*ta));
    ddf2 = a^2*(-0.72*cos(1.2*ta)-0.81*sin(1.8*ta));
    S.QD   = [phi.*f1; phi.*f2];
    S.DQD  = [dphi.*f1+phi.*df1; dphi.*f2+phi.*df2];
    S.DDQD = [ddphi.*f1+2*dphi.*df1+phi.*ddf1; ddphi.*f2+2*dphi.*df2+phi.*ddf2];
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
    % model-free PPC: its two levels get separate factors on a 2-D grid that
    % extends far above the grid of the other controllers (its gain varies with
    % 1/rho^2, by a factor (rho0/rho_inf)^2 = 39 over a run); this gives it more
    % tuning freedom than the other controllers, which favours this baseline
    kg1 = 2.^(-1:0.5:5); kg2 = 2.^(-1:0.5:3); n1 = numel(kg1); n2 = numel(kg2);
    [j1, j2, tt] = ndgrid(1:n1, 1:n2, 1:NT); j1 = j1(:); j2 = j2(:); tt = tt(:);
    Q8 = zeros(numel(j1), 4);
    parfor q = 1:numel(j1)
        Sq = S; Sq.kappa(8) = kg1(j1(q)); Sq.kappa_mf2 = kg2(j2(q));
        TR = make_trial(Sq, 3000+tt(q)); L = sim_ctrl(8, Sq, TR, struct());
        dv = ~all(isfinite(L.e(:))) || max(abs(L.e(:))) > 1;
        Q8(q,:) = [rmse_sum(L), 100*mean(L.sat), any(any(abs(L.e) >= Sq.RHO1)), dv];
    end
    RM8 = zeros(n1,n2); SM8 = RM8; NV8 = RM8; ND8 = RM8;
    for a1 = 1:n1
        for a2 = 1:n2
            m = Q8(j1==a1 & j2==a2, :);
            RM8(a1,a2) = mean(m(:,1)); SM8(a1,a2) = max(m(:,2)); NV8(a1,a2) = sum(m(:,3)); ND8(a1,a2) = sum(m(:,4));
        end
    end
    ok8 = ND8==0; drop8 = '';
    if any(ok8(:) & NV8(:)==0), ok8 = ok8 & NV8==0; else, drop8 = 'funnel'; end
    if any(ok8(:) & SM8(:)==0), ok8 = ok8 & SM8==0; elseif isempty(drop8), drop8 = 'saturation'; end
    r8 = RM8; r8(~ok8) = Inf; [rmin8, i8] = min(r8(:)); [s81, s82] = ind2sub([n1 n2], i8);
    save(fullfile(RESDIR,'gain_tuning.mat'), 'kgrid','RM','SM','NV','ND','TG','sel','dropped','NT', ...
        'kg1','kg2','RM8','SM8','NV8','ND8','s81','s82','drop8','rmin8');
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
    o2(fid, '\nMF-PPC (2-D grid; rows: position-level factor, columns: velocity-level factor)\n');
    o2(fid, '  trials (of %d) that diverged / left the funnel\n         ', NT); o2(fid, '%7.2f', kg2); o2(fid, '\n');
    for a1 = 1:n1
        o2(fid, '  %6.2f ', kg1(a1));
        for a2 = 1:n2, o2(fid, ' %2d/%-2d ', ND8(a1,a2), NV8(a1,a2)); end
        o2(fid, '\n');
    end
    o2(fid, '  settings without divergence in any trial: %d of %d; without divergence or funnel violation: %d\n', ...
        sum(ND8(:)==0), numel(ND8), sum(ND8(:)==0 & NV8(:)==0));
    if isfinite(rmin8)
        o2(fid, '  selected: kappa = %.4f (position level), %.4f (velocity level), RMSEsum %.2f mrad, max sat %.3f %%', ...
            kg1(s81), kg2(s82), 1e3*rmin8, SM8(s81,s82));
        if ~isempty(drop8), o2(fid, ' (%s condition dropped: no setting met it)', drop8); end
        o2(fid, '\n');
    else
        o2(fid, '  no setting avoided divergence in all tuning trials; the base gains (factors 1) are kept\n');
    end
    bad = any(abs(kgrid(sel) - S.kappa(1:nc)) > 1e-9);
    if isfinite(rmin8), bad = bad || abs(kg1(s81) - S.kappa(8)) > 1e-9 || abs(kg2(s82) - S.kappa_mf2) > 1e-9; end
    if bad
        o2(fid, '\nWARNING: the selected factors differ from S.kappa / S.kappa_mf2 in setup()\n');
    else
        o2(fid, '\nThe selected factors equal S.kappa and S.kappa_mf2 in setup().\n');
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
    xlabel('Bandwidth factor \chi'); ylabel('RMSE_{sum} (mrad)');
    legend('Location', 'northoutside', 'NumColumns', 3, 'Box', 'off');
    savefig_png(f, fullfile(FIGDIR, 'fig_gaintuning.png'));
end

function R = sweep_runs()
    % controllers of the funnel-width sweep: {index, options, label}
    R = {1, struct(), 'Proposed'; 1, struct('aw',0), 'Prop., fixed funnel'; 2, struct(), 'PID+AW'; ...
         3, struct(), 'SMC'; 4, struct(), 'BS'; 5, struct(), 'NFTSMC'; 6, struct(), 'ET-PPC'; ...
         8, struct(), 'MF-PPC'; 7, struct(), 'No adapt.'};
end

function robustness_test(S, RESDIR)
    % Robustness test fixed in advance (results/robustness_protocol.md): gains
    % of the nominal tuning, one condition changed at a time, seeds 4001-4020.
    conds = {'Payload x1.5','cond_mp',1.5; 'Payload x2','cond_mp',2.0; ...
             'Stiffness -20%','cond_K',0.8; 'Stiffness +20%','cond_K',1.2; ...
             'Faster x1.25','tscale',1.25; 'Faster x1.5','tscale',1.5};
    runs = sweep_runs();
    NT = 20; nc = size(conds,1); nr = size(runs,1);
    Z = zeros(nc, nr);
    RB = struct('LEFT',Z,'DIV',Z,'RMSE',Z,'SAT',Z,'TRIG',Z,'ETAMAX',Z,'LEFTW',Z,'PEAK',Z);
    for ic = 1:nc
        Sc = S; Sc.(conds{ic,2}) = conds{ic,3}; Sc = set_reference(Sc);
        Q = zeros(NT, nr, 8);
        parfor tr = 1:NT
            TR = make_trial(Sc, 4000+tr); row = zeros(nr, 8);
            for r = 1:nr
                L = sim_ctrl(runs{r,1}, Sc, TR, runs{r,2});
                dv = ~all(isfinite(L.e(:))) || max(abs(L.e(:))) > 1;
                lf = dv || any(any(abs(L.e) >= Sc.RHO1));
                lw = dv || any(any(abs(L.e) >= Sc.RHO1 + L.chi));
                pk = max(max(abs(L.e)./Sc.RHO1)); if ~isfinite(pk), pk = Inf; end
                row(r,:) = [lf, dv, rmse_sum(L), 100*mean(L.sat), 100*mean(L.trig), max(L.chi(:)), lw, pk];
            end
            Q(tr,:,:) = row;
        end
        for r = 1:nr
            m = squeeze(Q(:,r,:)); ok = m(:,2) == 0;
            RB.LEFT(ic,r) = sum(m(:,1)); RB.DIV(ic,r) = sum(m(:,2));
            RB.RMSE(ic,r) = mean(m(ok,3)); if ~any(ok), RB.RMSE(ic,r) = NaN; end
            RB.SAT(ic,r) = mean(m(:,4)); RB.TRIG(ic,r) = mean(m(:,5));
            if any(ok), RB.ETAMAX(ic,r) = max(m(ok,6)); else, RB.ETAMAX(ic,r) = NaN; end
            RB.LEFTW(ic,r) = sum(m(:,7)); RB.PEAK(ic,r) = median(m(:,8));
        end
        fprintf('  robustness: %s done\n', conds{ic,1});
    end
    save(fullfile(RESDIR,'robust_results.mat'), 'RB', 'conds', 'runs', 'NT');
    fid = fopen(fullfile(RESDIR,'robust.txt'),'w');
    o2(fid, 'Robustness test (protocol in robustness_protocol.md), %d trials per condition, seeds 4001-%d\n', NT, 4000+NT);
    f = {'LEFT','left the funnel (trials)','%7d'; 'DIV','diverged (trials)','%7d'; 'RMSE','RMSE sum, kept trials [mrad]','%7.1f'; ...
         'SAT','saturated samples [%]','%7.2f'; 'TRIG','update rate [%]','%7.1f'; 'ETAMAX','max widening [mrad]','%7.1f'; ...
         'LEFTW','left the widened funnel (trials)','%7d'; 'PEAK','median peak max|e|/rho','%7.2f'};
    for k = 1:size(f,1)
        o2(fid, '\n%s\n%-16s', f{k,2}, ''); o2(fid, '%12s', runs{:,3}); o2(fid, '\n');
        X = RB.(f{k,1}); if any(strcmp(f{k,1},{'RMSE','ETAMAX'})), X = 1e3*X; end
        for ic = 1:nc
            o2(fid, '%-16s', conds{ic,1}); o2(fid, strrep(f{k,3},'7','12'), X(ic,:)); o2(fid, '\n');
        end
    end
    fclose(fid);
end

function disturbance_test(S, RESDIR)
    % Disturbance stress test fixed in advance (results/disturbance_protocol.md):
    % torque pulse (50 ms) or load step (1 s) of amplitude A on both links,
    % random signs and onset in [4,10] s, seeds 6001-6020, nominal gains.
    amps = [2.5 5 10 15 20 30]; durs = [0.05 1.0]; dnames = {'Pulse','Step'};
    conds = cell(0,3);
    for d = 1:2, for a = amps, conds(end+1,:) = {sprintf('%s %4.1f Nm', dnames{d}, a), a, durs(d)}; end, end %#ok<AGROW>
    runs = sweep_runs();
    NT = 20; nc = size(conds,1); nr = size(runs,1);
    Z = zeros(nc, nr);
    DB = struct('LEFT',Z,'DIV',Z,'PEAK',Z,'RMSE',Z,'SAT',Z,'ETAMAX',Z,'LEFTW',Z);
    QA = zeros(nc, NT, nr, 7);    % per-trial outcomes (paired: same trial for every controller)
    for ic = 1:nc
        Sc = S; Sc.dp_amp = conds{ic,2}; Sc.dp_dur = conds{ic,3};
        Q = zeros(NT, nr, 7);
        parfor tr = 1:NT
            TR = make_trial(Sc, 6000+tr); row = zeros(nr, 7);
            for r = 1:nr
                L = sim_ctrl(runs{r,1}, Sc, TR, runs{r,2});
                dv = ~all(isfinite(L.e(:))) || max(abs(L.e(:))) > 1;
                lf = dv || any(any(abs(L.e) >= Sc.RHO1));
                lw = dv || any(any(abs(L.e) >= Sc.RHO1 + L.chi));
                pk = max(max(abs(L.e)./Sc.RHO1)); if ~isfinite(pk), pk = Inf; end
                row(r,:) = [lf, dv, pk, rmse_sum(L), 100*mean(L.sat), max(L.chi(:)), lw];
            end
            Q(tr,:,:) = row;
        end
        QA(ic,:,:,:) = Q;
        for r = 1:nr
            m = squeeze(Q(:,r,:)); ok = m(:,2) == 0;
            DB.LEFT(ic,r) = sum(m(:,1)); DB.DIV(ic,r) = sum(m(:,2)); DB.PEAK(ic,r) = median(m(:,3));
            if any(ok), DB.RMSE(ic,r) = mean(m(ok,4)); DB.ETAMAX(ic,r) = max(m(ok,6));
            else, DB.RMSE(ic,r) = NaN; DB.ETAMAX(ic,r) = NaN; end
            DB.SAT(ic,r) = mean(m(:,5)); DB.LEFTW(ic,r) = sum(m(:,7));
        end
        fprintf('  disturbance: %s done\n', conds{ic,1});
    end
    save(fullfile(RESDIR,'dist_results.mat'), 'DB', 'QA', 'conds', 'runs', 'NT', 'amps', 'durs');
    % exact two-sided McNemar test, proposed controller (run 1) against each other run,
    % on 'left the funnel' and on 'lost stability' (paired trials)
    fid = fopen(fullfile(RESDIR,'dist_mcnemar.txt'),'w');
    o2(fid, 'Exact McNemar test (two-sided), proposed controller against each controller, paired trials\n');
    o2(fid, 'Entries: b/c p, b = trials only the proposed controller failed, c = trials only the other failed\n');
    for kk = 1:2
        lbl = {'left the funnel', 'lost stability'};
        o2(fid, '\n%s\n%-16s', lbl{kk}, ''); o2(fid, '%20s', runs{2:end,3}); o2(fid, '\n');
        for ic = 1:nc
            o2(fid, '%-16s', conds{ic,1});
            for r = 2:nr
                a1 = QA(ic,:,1,kk) > 0; ar = QA(ic,:,r,kk) > 0;
                b = sum(a1 & ~ar); c = sum(~a1 & ar);
                if b + c == 0, p = 1; else, p = min(1, 2*binocdf(min(b,c), b+c, 0.5)); end
                o2(fid, '%20s', sprintf('%d/%d p=%.3g', b, c, p));
            end
            o2(fid, '\n');
        end
    end
    fclose(fid);
    fid = fopen(fullfile(RESDIR,'dist.txt'),'w');
    o2(fid, 'Disturbance stress test (protocol in disturbance_protocol.md), %d trials per condition, seeds 6001-%d\n', NT, 6000+NT);
    f = {'LEFT','left the funnel (trials)','%12d'; 'DIV','diverged (trials)','%12d'; ...
         'PEAK','median peak max|e|/rho','%12.2f'; 'RMSE','RMSE sum, kept trials [mrad]','%12.1f'; ...
         'SAT','saturated samples [%]','%12.2f'; 'ETAMAX','max widening [mrad]','%12.1f'; ...
         'LEFTW','left the widened funnel (trials)','%12d'};
    for k = 1:size(f,1)
        o2(fid, '\n%s\n%-16s', f{k,2}, ''); o2(fid, '%20s', runs{:,3}); o2(fid, '\n');
        X = DB.(f{k,1}); if any(strcmp(f{k,1},{'RMSE','ETAMAX'})), X = 1e3*X; end
        for ic = 1:nc
            o2(fid, '%-16s', conds{ic,1}); o2(fid, strrep(f{k,3},'12','20'), X(ic,:)); o2(fid, '\n');
        end
    end
    fclose(fid);
end

function longsat_test(S, RESDIR)
    % Long-horizon saturation test (protocol: results/longsat_protocol.md):
    % 60 s runs, widening and fixed funnel, rho_inf below and above rho_c.
    S.T = 60; S.t = 0:S.Ts:S.T; S.N = numel(S.t); S = set_reference(S);
    rg = [0.040 0.045 0.055 0.070 0.080]; NT = 10; runs = {struct(), 'widening'; struct('aw',0), 'fixed'};
    LS = struct();
    for g = 1:numel(rg)
        Sg = set_funnel(S, rg(g)*[1;1]);
        for r = 1:2
            Q = zeros(NT, 8); opt = runs{r,1};
            parfor tr = 1:NT
                L = sim_ctrl(1, Sg, make_trial(Sg, 7000+tr), opt);
                st = find(L.sat); late = any(st >= find(Sg.t >= 40, 1));
                if isempty(st), nep = 0; tl = 0; else, nep = 1 + sum(diff(st) > 500); tl = Sg.t(st(end)); end
                dv = ~all(isfinite(L.e(:))) || max(abs(L.e(:))) > 1;
                lf = dv || any(any(abs(L.e) >= Sg.RHO1));
                lw = dv || any(any(abs(L.e) >= Sg.RHO1 + L.chi));
                Q(tr,:) = [late, max(L.chi(:,end)) > 1e-6, nep, tl, lf, lw, dv, 100*mean(L.sat)];
            end
            LS(g,r).Q = Q;
            fprintf('  longsat rho_inf=%.3f %s: late sat %d/%d, eta(T)>0 %d, episodes %g, last sat %.1f s, left %d, left widened %d, diverged %d\n', ...
                rg(g), runs{r,2}, sum(Q(:,1)), NT, sum(Q(:,2)), median(Q(:,3)), median(Q(:,4)), sum(Q(:,5)), sum(Q(:,6)), sum(Q(:,7)));
        end
    end
    save(fullfile(RESDIR,'longsat.mat'), 'LS', 'rg', 'runs', 'NT');
    fid = fopen(fullfile(RESDIR,'longsat.txt'),'w');
    o2(fid, 'Long-horizon saturation test (protocol in longsat_protocol.md), 60 s, %d trials, seeds 7001-%d\n', NT, 7000+NT);
    o2(fid, '%-8s %-9s %9s %9s %9s %10s %6s %8s %6s %7s\n', 'rho_inf', 'funnel', 'sat>=40s', 'eta(T)>0', 'episodes', 'last sat', 'left', 'left w.', 'div.', 'sat %');
    for g = 1:numel(rg)
        for r = 1:2
            Q = LS(g,r).Q;
            o2(fid, '%-8.3f %-9s %9d %9d %9g %9.1fs %6d %8d %6d %7.2f\n', rg(g), runs{r,2}, sum(Q(:,1)), sum(Q(:,2)), ...
                median(Q(:,3)), median(Q(:,4)), sum(Q(:,5)), sum(Q(:,6)), sum(Q(:,7)), mean(Q(:,8)));
        end
    end
    fclose(fid);
end

function design_table(S, RESDIR)
    % Drive specification -> predicted narrowest funnel (Proposition 1), from the
    % linearization only (no simulation). Servo critically damped, kv = 2 sqrt(kp).
    % rc_max: largest critical width over the frozen configurations and payload
    % phases; s_c = lam/rc_max^2; rho_star: predicted narrowest final width.
    kps = [100 225 400 900 1600]; wfs = [30 60 120]; lags = [0.002 0.004 0.008];
    q2g = linspace(-0.8, 0.8, 9); mps = [0 0.8 1.5 1.1];
    rows = zeros(0, 6);
    for lag = lags
        for wf = wfs
            for kp = kps
                Si = S; Si.kp = kp; Si.kv = 2*sqrt(kp); Si.wf = wf; Si.tau_lp = lag;
                rcm = 0;
                for mp = mps
                    for q2 = q2g
                        r = crit_rho(Si, 1, mp, [0; q2]);
                        if isnan(r), r = Inf; end          % unstable at every width up to 0.5 rad
                        rcm = max(rcm, r);
                    end
                end
                if isinf(rcm), rs = Inf; else, rs = predicted_width(Si, 1); end
                rows(end+1,:) = [kp, wf, 1e3*lag, rcm, Si.lam(1)/rcm^2, rs]; %#ok<AGROW>
            end
        end
    end
    DT = rows; save(fullfile(RESDIR,'design_table.mat'), 'DT');
    fid = fopen(fullfile(RESDIR,'design_table.txt'),'w');
    o2(fid, 'Drive specification -> narrowest funnel (Proposition 1), lambda = %.3g, kv = 2 sqrt(kp)\n', S.lam(1));
    o2(fid, '%6s %6s %7s %10s %12s %10s\n', 'kp', 'wf', 'lag ms', 'rho_c max', 's_c [1/rad2]', 'rho_inf*');
    for i = 1:size(DT,1), o2(fid, '%6g %6g %7g %10.4f %12.1f %10.4f\n', DT(i,:)); end
    fclose(fid);
end

function sensitivity_test(S, RESDIR)
    % Sensitivity of the proposed controller to the servo gain kp and to the
    % trigger threshold delta1 (results/sensitivity_fidelity_protocol.md), on
    % the 50 Monte-Carlo trials of the main study (seeds 1-50), one change at a time.
    cfg = {'nominal', struct(), struct(); ...
           'k_p = 225', struct('kp',225,'kv',30), struct(); 'k_p = 900', struct('kp',900,'kv',60), struct(); ...
           'k_p = 1600', struct('kp',1600,'kv',80), struct(); ...
           'delta_1 = 0.6', struct(), struct('d1',0.6); 'delta_1 = 2.4', struct(), struct('d1',2.4); ...
           'delta_1 = 4.0', struct(), struct('d1',4.0)};
    NT = 50; nc = size(cfg,1); Q = zeros(nc, NT, 7);
    for ic = 1:nc
        Sc = apply_cfg(S, cfg{ic,2}); opt = cfg{ic,3}; row = zeros(NT, 7);
        parfor tr = 1:NT
            L = sim_ctrl(1, Sc, make_trial(Sc, tr), opt);
            row(tr,:) = run_stats(Sc, L);
        end
        Q(ic,:,:) = row;
        fprintf('  sensitivity: %s done\n', cfg{ic,1});
    end
    save(fullfile(RESDIR,'sensitivity.mat'), 'Q', 'cfg', 'NT');
    fid = fopen(fullfile(RESDIR,'sensitivity.txt'),'w');
    o2(fid, 'Sensitivity of the proposed controller (protocol in sensitivity_fidelity_protocol.md), %d trials, seeds 1-%d\n', NT, NT);
    stats_table(fid, cfg(:,1), Q);
    fclose(fid);
end

function fidelity_test(S, RESDIR)
    % Implementation effects (results/sensitivity_fidelity_protocol.md): network
    % delay on the controller-to-drive channel, 16-bit encoders on q and theta,
    % 12-bit torque command over +-umax; all controllers, seeds 1-50.
    cfg = {'delay 2 ms + quant.', 2, 2*pi/2^16, 2*S.umax/2^12; 'delay 5 ms + quant.', 5, 2*pi/2^16, 2*S.umax/2^12};
    cs = 1:7; names = {'Proposed','PID+AW','SMC','BS','NFTSMC','ET-PPC','Prop. (no adapt.)'};
    NT = 50; nc = size(cfg,1); FQ = zeros(nc, numel(cs), NT, 7);
    for ic = 1:nc
        Sc = S; Sc.delay_n = cfg{ic,2}; Sc.q_enc = cfg{ic,3}; Sc.q_dac = cfg{ic,4};
        R = zeros(NT, numel(cs), 7);
        parfor tr = 1:NT
            TR = make_trial(Sc, tr); row = zeros(numel(cs), 7);
            for j = 1:numel(cs), row(j,:) = run_stats(Sc, sim_ctrl(cs(j), Sc, TR, struct())); end
            R(tr,:,:) = row;
        end
        FQ(ic,:,:,:) = permute(R, [2 1 3]);
        fprintf('  fidelity: %s done\n', cfg{ic,1});
    end
    save(fullfile(RESDIR,'fidelity.mat'), 'FQ', 'cfg', 'names', 'NT');
    fid = fopen(fullfile(RESDIR,'fidelity.txt'),'w');
    o2(fid, 'Implementation effects (protocol in sensitivity_fidelity_protocol.md), %d trials, seeds 1-%d\n', NT, NT);
    for ic = 1:nc
        o2(fid, '\n%s: delay %d samples, encoder step %.3g rad, torque step %.3g N m\n', cfg{ic,1}, cfg{ic,2}, cfg{ic,3}, cfg{ic,4});
        stats_table(fid, names, squeeze(FQ(ic,:,:,:)));
    end
    fclose(fid);
end

function v = run_stats(S, L)
    % [left funnel, lost stability, RMSE sum, update rate %, min inter-event s, saturated %, max|e|/rho]
    dv = ~all(isfinite(L.e(:))) || max(abs(L.e(:))) > 1;
    lf = dv || any(any(abs(L.e) >= S.RHO1));
    ev = find(L.trig); if numel(ev) > 1, mi = min(diff(ev))*S.Ts; else, mi = NaN; end
    v = [lf, dv, rmse_sum(L), 100*mean(L.trig), mi, 100*mean(L.sat), max(max(abs(L.e)./S.RHO1))];
end

function stats_table(fid, rn, Q)
    o2(fid, '%-20s %6s %6s %12s %10s %10s %10s %10s\n', '', 'left', 'div.', 'RMSE [mrad]', 'update %', 'MIET [ms]', 'sat. %', 'max e/rho');
    for i = 1:numel(rn)
        m = squeeze(Q(i,:,:)); ok = m(:,2) == 0;
        o2(fid, '%-20s %6d %6d %12.1f %10.1f %10.0f %10.3f %10.3f\n', rn{i}, sum(m(:,1)), sum(m(:,2)), ...
            1e3*mean(m(ok,3)), mean(m(:,4)), 1e3*min(m(:,5)), mean(m(:,6)), median(m(:,7)));
    end
end

function paired_stats(RESDIR)
    % Paired effect sizes for Table 6 (main Monte-Carlo campaign): proposed minus
    % baseline, mean difference with 95% t-interval and the matched-pairs
    % rank-biserial correlation r = (W+ - W-)/(W+ + W-) (negative: proposed lower).
    R = load(fullfile(RESDIR,'mc_results.mat')); A = R.A; names = R.names;
    mets = {'RMSE sum [mrad]', 1e3*(A.RMSE1 + A.RMSE2); 'max|e|/rho', A.XIMAX; 'Chattering [N m/s]', A.CHAT};
    fid = fopen(fullfile(RESDIR,'paired_effects.txt'),'w');
    o2(fid, 'Paired differences, proposed minus baseline, %d trials (main campaign)\n', size(A.RMSE1,1));
    PE = struct();
    for k = 1:size(mets,1)
        X = mets{k,2}; o2(fid, '\n%s\n', mets{k,1});
        for c = 2:6
            d = X(:,1) - X(:,c); n = numel(d); md = mean(d); h = tinv(0.975, n-1)*std(d)/sqrt(n);
            rk = tiedrank(abs(d)); wp = sum(rk(d > 0)); wm = sum(rk(d < 0)); r = (wp - wm)/(wp + wm);
            o2(fid, '  vs %-8s mean diff %9.3f  95%% CI [%9.3f, %9.3f]  rank-biserial r = %6.2f  (%.1f%% of baseline mean)\n', ...
                names{c}, md, md - h, md + h, r, 100*md/mean(X(:,c)));
            PE(k,c).md = md; PE(k,c).lo = md - h; PE(k,c).hi = md + h; PE(k,c).r = r;
        end
    end
    fclose(fid);
    save(fullfile(RESDIR,'paired_effects.mat'), 'PE', 'mets');
end

function cfgs = critw2_cfgs(S)
    % configurations of the refined critical-width study (critical_width2_protocol.md):
    % the six of the original study, then three new ones
    cfgs = {'Proposed', 1, struct(); 'Proposed, \Lambda/2', 1, struct('lam',S.lam/2); ...
            'Proposed, k_p = 225', 1, struct('kp',225,'kv',30); 'Proposed, k_p = 900', 1, struct('kp',900,'kv',60); ...
            'ET-PPC', 6, struct(); 'Proposed, no torque limit', 1, struct('umax',1e9); ...
            'Proposed, \Lambda x2', 1, struct('lam',2*S.lam); 'Proposed, k_1 = 4', 1, struct('k1',[4;4]); ...
            'Proposed, \omega_f = 40', 1, struct('wf',40)};
end

function Si = apply_cfg(S, f)
    Si = S; fn = fieldnames(f);
    for k = 1:numel(fn), Si.(fn{k}) = f.(fn{k}); end
end

function critical_width2(S, RESDIR, stage)
    % Refined narrowest funnel (protocol: results/critical_width2_protocol.md).
    % stage 'pred': predictions only (written before any grid simulation);
    % stage 'grid': fixed-funnel simulations on the fine width grid.
    cfgs = critw2_cfgs(S); nc = size(cfgs,1); NT = 10; rref = 0.08;
    rg = 0.030:0.005:0.110;
    hfun = @(x) (1 + 2*x.*atanh(x))./(1 - x.^2).^2; mfun = @(x) 1 - 2*x.*atanh(x);
    if strcmp(stage,'pred')
        P1 = zeros(nc,1); P2 = P1; EREF = cell(nc,1);
        for i = 1:nc
            Si = apply_cfg(S, cfgs{i,3}); Sr = set_funnel(Si, rref*[1;1]);
            E = cell(1,NT);
            parfor tr = 1:NT
                L = sim_ctrl(cfgs{i,2}, Sr, make_trial(Sr, 5000+tr), struct('aw',0));
                E{tr} = abs(L.e(:, Sr.t >= 2));
            end
            Ea = [E{:}]; EREF{i} = Ea;
            gf = @(r) [mean(hfun(min(Ea./r, 0.999)), 2), mean(mfun(min(Ea./r, 0.999)), 2)];
            P1(i) = predicted_width(Si, cfgs{i,2});
            P2(i) = predicted_width(Si, cfgs{i,2}, gf);
            fprintf('  %-28s rho* = %.4f   rho*_2 = %.4f   (rms|e| at 0.08: %.1f / %.1f mrad)\n', ...
                strrep(cfgs{i,1},'\',''), P1(i), P2(i), 1e3*sqrt(mean(Ea.^2,2)));
        end
        save(fullfile(RESDIR,'critical_width2_pred.mat'), 'P1', 'P2', 'cfgs', 'rref');
        fid = fopen(fullfile(RESDIR,'critical_width2_pred.txt'),'w');
        fprintf(fid, 'Refined narrowest funnel: predictions, computed before the grid simulations (%s)\n', datestr(now));
        fprintf(fid, '%-28s %9s %9s\n', 'configuration', 'rho*', 'rho*_2');
        for i = 1:nc, fprintf(fid, '%-28s %9.4f %9.4f\n', strrep(cfgs{i,1},'\',''), P1(i), P2(i)); end
        fclose(fid); return
    end
    PR = load(fullfile(RESDIR,'critical_width2_pred.mat'));
    [ii, jj, tt] = ndgrid(1:nc, 1:numel(rg), 1:NT); ii = ii(:); jj = jj(:); tt = tt(:);
    V = zeros(numel(ii),1);
    parfor q = 1:numel(ii)
        Sq = set_funnel(apply_cfg(S, cfgs{ii(q),3}), rg(jj(q))*[1;1]);
        L = sim_ctrl(cfgs{ii(q),2}, Sq, make_trial(Sq, 5000+tt(q)), struct('aw',0));
        V(q) = ~all(isfinite(L.e(:))) || any(any(abs(L.e) >= Sq.RHO1));
    end
    OUT = zeros(nc, numel(rg));
    for i = 1:nc, for j = 1:numel(rg), OUT(i,j) = sum(V(ii==i & jj==j)); end, end
    W = NaN(nc,1);
    for i = 1:nc
        j = find(cumsum(OUT(i,end:-1:1)) > 0, 1);       % first failing width, counted from the widest
        if isempty(j), W(i) = rg(1); elseif j > 1, W(i) = rg(end-j+2); end
    end
    E1 = (PR.P1 - W)./W; E2 = (PR.P2 - W)./W;
    save(fullfile(RESDIR,'critical_width2.mat'), 'OUT', 'rg', 'cfgs', 'NT', 'W', 'E1', 'E2', 'PR');
    fid = fopen(fullfile(RESDIR,'critical_width2.txt'),'w');
    o2(fid, 'Refined narrowest funnel (protocol in critical_width2_protocol.md); fixed funnel, seeds 5001-%d\n', 5000+NT);
    o2(fid, 'Trials (of %d) that left the funnel\n%-28s', NT, 'rho_inf'); o2(fid, '%6.3f', rg); o2(fid, '\n');
    for i = 1:nc, o2(fid, '%-28s', strrep(cfgs{i,1},'\','')); o2(fid, '%6d', OUT(i,:)); o2(fid, '\n'); end
    o2(fid, '\n%-28s %9s %9s %16s %9s %9s\n', 'configuration', 'rho*', 'rho*_2', 'observed', 'err rho*', 'err rho*_2');
    for i = 1:nc
        o2(fid, '%-28s %9.4f %9.4f    (%.3f, %.3f] %8.1f%% %8.1f%%\n', strrep(cfgs{i,1},'\',''), PR.P1(i), PR.P2(i), ...
            W(i)-0.005, W(i), 100*E1(i), 100*E2(i));
    end
    o2(fid, '\nMean |error|, all nine: rho* %.1f %%, rho*_2 %.1f %%\n', 100*mean(abs(E1)), 100*mean(abs(E2)));
    o2(fid, 'New configurations (7-9) within 10 %% of w: rho* %d of 3, rho*_2 %d of 3\n', ...
        sum(abs(E1(7:9)) <= 0.10), sum(abs(E2(7:9)) <= 0.10));
    fclose(fid);
end

function critical_width(S, RESDIR, FIGDIR)
    % Narrowest funnel: prediction from the linearized closed loop (Proposition 1)
    % against simulations with a fixed funnel (validation seeds 5001-5010).
    cfgs = {'Proposed', 1, struct(); 'Proposed, \Lambda/2', 1, struct('lam',S.lam/2); ...
            'Proposed, k_p = 225', 1, struct('kp',225,'kv',30); 'Proposed, k_p = 900', 1, struct('kp',900,'kv',60); ...
            'ET-PPC', 6, struct(); 'Proposed, no torque limit', 1, struct('umax',1e9)};
    rg = [0.030 0.035 0.040 0.045 0.050 0.055 0.060 0.065 0.070 0.080]; NT = 10;
    nc = size(cfgs,1); PRED = zeros(nc,1); MONO = true(nc,1); RC0 = zeros(nc,1);
    for i = 1:nc
        Si = S; f = cfgs{i,3}; fn = fieldnames(f);
        for k = 1:numel(fn), Si.(fn{k}) = f.(fn{k}); end
        PRED(i) = predicted_width(Si, cfgs{i,2});
        % unstable for every width below rho_c? (checked on a grid, all phases and angles)
        for mp = [0 0.8 1.5 1.1]
            for q2 = linspace(-0.8, 0.8, 9)
                rc = crit_rho(Si, cfgs{i,2}, mp, [0; q2]);
                RC0(i) = max(RC0(i), rc);
                for r = rc*linspace(0.2, 0.995, 40)
                    MONO(i) = MONO(i) && max(real(eig(lin_A(Si, cfgs{i,2}, mp, r, [0; q2])))) > 0;
                end
            end
        end
    end
    [ii, jj, tt] = ndgrid(1:nc, 1:numel(rg), 1:NT); ii = ii(:); jj = jj(:); tt = tt(:);
    V = zeros(numel(ii),1); SAT = V;
    parfor q = 1:numel(ii)
        Sq = set_funnel(S, rg(jj(q))*[1;1]); f = cfgs{ii(q),3}; fn = fieldnames(f);
        for k = 1:numel(fn), Sq.(fn{k}) = f.(fn{k}); end
        L = sim_ctrl(cfgs{ii(q),2}, Sq, make_trial(Sq, 5000+tt(q)), struct('aw',0));
        V(q) = ~all(isfinite(L.e(:))) || any(any(abs(L.e) >= Sq.RHO1)); SAT(q) = 100*mean(L.sat);
    end
    OUT = zeros(nc, numel(rg)); OUTS = OUT;
    for i = 1:nc
        for j = 1:numel(rg), OUT(i,j) = sum(V(ii==i & jj==j)); OUTS(i,j) = mean(SAT(ii==i & jj==j)); end
    end
    save(fullfile(RESDIR,'critical_width.mat'), 'OUT', 'OUTS', 'rg', 'cfgs', 'NT', 'PRED', 'MONO', 'RC0');
    fid = fopen(fullfile(RESDIR,'critical_width.txt'),'w');
    o2(fid, 'Trials (of %d) that left the funnel (fixed funnel, seeds 5001-%d) and predicted narrowest final width\n%-28s', NT, 5000+NT, 'rho_inf');
    o2(fid, '%7.3f', rg); o2(fid, '   predicted  max rho_c  unstable below rho_c\n');
    for i = 1:nc
        o2(fid, '%-28s', strrep(cfgs{i,1},'\Lambda','Lambda')); o2(fid, '%7d', OUT(i,:));
        o2(fid, '   %.4f     %.4f     %d\n', PRED(i), RC0(i), MONO(i));
    end
    fclose(fid);
    draw_critwidth(load(fullfile(RESDIR,'critical_width.mat')), FIGDIR);
end

function draw_critwidth(C, FIGDIR)
    % trials that left the (fixed) funnel versus its final width, one panel per
    % configuration; dashed line: width predicted by the linearization
    set(groot,'defaultAxesFontSize',8,'defaultTextFontSize',8,'defaultLineLineWidth',1.1, ...
        'defaultAxesFontName','Helvetica','defaultLegendFontSize',8,'defaultAxesTickDir','out');
    if isfield(C,'PR'), C.PRED = C.PR.P1; end           % nine configurations (CRITW2)
    nc = size(C.cfgs,1); nr = 2 + (nc > 6); ncol = ceil(nc/nr); f = newfig(17.0, 4.3*nr);
    tl = tiledlayout(f, nr, ncol, 'TileSpacing','compact','Padding','compact');
    for i = 1:nc
        nexttile(tl); hold on; box on; grid on;
        bar(1e3*C.rg, C.OUT(i,:), 0.8, 'FaceColor', [.45 .45 .45], 'EdgeColor', 'none');
        xline(1e3*C.PRED(i), 'k--', 'LineWidth', 1.3);
        xlim([1e3*C.rg(1)-4 1e3*C.rg(end)+4]); ylim([0 C.NT+0.5]);
        tt = C.cfgs{i,1}; if i > 6, tt = [tt ' (new)']; end
        title(sprintf('(%s) %s', char('a'+i-1), tt), 'FontWeight','normal');
        if mod(i-1, ncol) == 0, ylabel(sprintf('Trials outside (of %d)', C.NT)); end
        if i > (nr-1)*ncol, xlabel('Final funnel width \rho_\infty (mrad)'); end
    end
    savefig_png(f, fullfile(FIGDIR, 'fig_critwidth.png'));
end

function rc = predicted_width(S, c, gf)
    % smallest final width rho_inf for which the linearization stays stable in
    % every payload phase of the nominal schedule, at the worst link-2 angle;
    % optional gf: incremental-gain factors (refined prediction, CRITW2)
    phases = [0 3; 3 7; 7 10; 10 S.T]; mps = [0 0.8 1.5 1.1];
    q2g = linspace(-0.8, 0.8, 9); rc = 0;
    for j = 1:4
        rj = 0;
        for q2 = q2g
            if nargin < 3, rj = max(rj, crit_rho(S, c, mps(j), [0; q2]));
            else, rj = max(rj, crit_rho(S, c, mps(j), [0; q2], gf)); end
        end
        te = phases(j,2); E = exp(-S.ell(1)*te);       % funnel at the end of the phase
        rc = max(rc, (rj - S.rho0(1)*E)/(1 - E));      % rho(te) >= rj
    end
end

function rc = crit_rho(S, c, mp, q, gf)
    % largest width at which the linearized closed loop is unstable (bisection);
    % optional gf(r) -> [h; m] (2x2): incremental-gain factors at width r
    if nargin < 5
        f = @(r) max(real(eig(lin_A(S, c, mp, r, q))));
    else
        f = @(r) max(real(eig(lin_A_gf(S, c, mp, r, q, gf(r)))));
    end
    lo = 0.005; hi = 0.5;
    if f(hi) > 0, rc = NaN; return; end
    if f(lo) <= 0, rc = 0; return; end
    for it = 1:50, mid = sqrt(lo*hi); if f(mid) > 0, lo = mid; else, hi = mid; end, end
    rc = hi;
end

function A = lin_A(S, c, mp, rho, q)
    % Closed loop linearized about the reference (xi = 0, constant funnel width
    % rho, exact stiffness, payload estimate converged, no noise, no
    % disturbance, continuous transmission, no saturation).
    % State per joint: e, de, theta, dtheta, delta_f, ddelta_f, u_a.
    A = lin_A_gf(S, c, mp, rho, q, ones(2,2));
end

function A = lin_A_gf(S, c, mp, rho, q, HM)
    % As lin_A, with the incremental gains at a normalized error xi ~= 0:
    % funnel stiffness Lam*h(xi)/rho^2 and position gain K1*m(xi), where
    % h = (1 + 2 xi atanh xi)/(1 - xi^2)^2 and m = 1 - 2 xi atanh xi.
    % HM = [h, m] (2x2, one row per joint); HM = ones gives lin_A (xi = 0).
    S = scale_gains(S, c, S.kappa(c)); P = S.P;
    M = robot_dynamics(q, [0;0], P.m1, P.m2+mp, P); n = 2; I = eye(n);
    K = diag(S.K0); J = diag(S.Jm); b = diag(S.B0); B = diag(S.Bm);
    H = HM(:,1); Mf = HM(:,2);
    switch c
        case 1   % proposed: tau* = Mh*dalpha + B dq - Lam R eps - kap Mh z
            Mh = M; K1 = diag(S.k1.*Mf); Sf = diag(S.lam.*H)/rho^2;
            Te = -(Sf + S.kap2*Mh*K1); Tv = -(Mh*K1 + S.kap2*Mh - b);
            Ae = -(Mh\Sf + S.kap2*K1); Av = -(K1 + S.kap2*I);
        case 6   % ET-PPC: a = -R eps - K2p z - kd de, tau* = Mnom a + B dq
            Mh = robot_dynamics(q, [0;0], P.m1, P.m2, P);
            ae = -(diag(H)/rho^2 + diag(S.K2p.*S.K1p.*Mf)); av = -(diag(S.K2p) + S.kd_p*I);
            Te = Mh*ae; Tv = Mh*av + b; Ae = ae; Av = av;
    end
    ie = 1:n; iv = n+(1:n); it = 2*n+(1:n); iw = 3*n+(1:n); id = 4*n+(1:n); idd = 5*n+(1:n); iu = 6*n+(1:n);
    A = zeros(7*n); De = K\Te; Dv = K\Tv;
    A(ie,iv) = I; A(iv,ie) = -M\K; A(iv,it) = M\K; A(iv,iv) = -M\b;                       % links
    A(it,iw) = I; A(iw,ie) = J\K; A(iw,it) = -J\K; A(iw,iw) = -J\B; A(iw,iu) = J\I;      % motors
    Fe = S.wf^2*De; Fv = S.wf^2*Dv; Fd = -S.wf^2*I; Fdd = -2*S.wf*I;                     % command filter
    A(id,idd) = I; A(idd,ie) = Fe; A(idd,iv) = Fv; A(idd,id) = Fd; A(idd,idd) = Fdd;
    U = zeros(n, 7*n);                                                                   % drive servo
    U(:,ie) = -K + J*(Ae + Fe + S.kp*I + S.kp*De); U(:,iv) = J*(Av + Fv + S.kv*I + S.kp*Dv);
    U(:,it) = K - J*S.kp; U(:,iw) = B - J*S.kv; U(:,id) = J*Fd; U(:,idd) = J*(Fdd + S.kv*I);
    A(iu,:) = U/S.tau_lp; A(iu,iu) = A(iu,iu) - I/S.tau_lp;                              % actuator lag
    if isfield(S,'lin_meas') && S.lin_meas
        % measurement model of the simulation: link-velocity low-pass filter
        % (pole -ln(1-lp_v)/Ts) and the half-sample delay of the zero-order
        % hold (first-order Pade); the controller sees the filtered velocity
        pv = -log(1-S.lp_v)/S.Ts; Td = S.Ts/2; N0 = 7*n; ivf = N0+(1:n); iz = N0+n+(1:n);
        A2 = zeros(N0+2*n); A2(1:N0,1:N0) = A;
        A2(idd,ivf) = A(idd,iv); A2(idd,iv) = 0;
        U2 = zeros(n,N0+2*n); U2(:,1:N0) = U; U2(:,ivf) = U(:,iv); U2(:,iv) = 0;
        A2(ivf,iv) = pv*I; A2(ivf,ivf) = -pv*I;
        A2(iz,:) = (4/Td)*U2; A2(iz,iz) = A2(iz,iz) - (2/Td)*I;     % w' = (2/Td)(2u_c - w)
        A2(iu,:) = -U2/S.tau_lp; A2(iu,iz) = A2(iu,iz) + I/S.tau_lp; % lag input w - u_c
        A2(iu,iu) = A2(iu,iu) - I/S.tau_lp;
        A = A2;
    end
end

function mf_original(S, RESDIR)
    % MF-PPC under conditions closer to its original paper: ideal actuator
    % (no lag, no torque limit), start at rest on the reference; then also
    % without measurement noise and without the link disturbance.
    % Base gains, nominal funnel, seeds 5001-5010; the proposed controller for reference.
    cnd = {'shared setup (as in the study)', 0, 0, 0; 'ideal actuator, start at rest', 1, 0, 0; ...
           '+ no measurement noise', 1, 1, 0; '+ no disturbance', 1, 1, 1};
    NT = 10; cs = [8 1]; R = zeros(size(cnd,1), numel(cs), 3);
    for ic = 1:size(cnd,1)
        Si = S;
        if cnd{ic,2}, Si.tau_lp = Si.Ts; Si.umax = 1e9; end
        for jc = 1:numel(cs)
            V = zeros(NT,3);
            parfor tr = 1:NT
                TR = make_trial(Si, 5000+tr);
                if cnd{ic,2}, TR.x0 = zeros(8,1); end
                if cnd{ic,3}, TR.NQ(:) = 0; TR.NVQ(:) = 0; TR.NTH(:) = 0; TR.NVTH(:) = 0; end
                if cnd{ic,4}, TR.TD(:) = 0; end
                L = sim_ctrl(cs(jc), Si, TR, struct('aw',0));
                dv = ~all(isfinite(L.e(:))) || max(abs(L.e(:))) > 1;
                lf = dv || any(any(abs(L.e) >= Si.RHO1));
                rm = NaN; if ~dv, rm = 1e3*sum(sqrt(mean(L.e.^2,2))); end
                V(tr,:) = [lf dv rm];
            end
            R(ic,jc,:) = [sum(V(:,1)) sum(V(:,2)) mean(V(~V(:,2),3))];
        end
    end
    fid = fopen(fullfile(RESDIR,'mf_original.txt'),'w');
    o2(fid, 'MF-PPC under original-paper conditions (base gains, seeds 5001-%d)\n', 5000+NT);
    o2(fid, '%-34s %28s %28s\n', 'condition', 'MF-PPC left/div/RMSE', 'Proposed left/div/RMSE');
    for ic = 1:size(cnd,1)
        o2(fid, '%-34s %10d %6d %10.1f %10d %6d %10.1f\n', cnd{ic,1}, R(ic,1,1), R(ic,1,2), R(ic,1,3), R(ic,2,1), R(ic,2,2), R(ic,2,3));
    end
    fclose(fid);
end

function servo_pf_test(S, RESDIR)
    % Servo P-term on the filtered deflection delta_f instead of delta*_k:
    % 50 Monte-Carlo trials (seeds 1-50) and fixed-funnel widths (seeds 5001-5010)
    NT = 50; rg = 0.040:0.005:0.070; NW = 10; R = zeros(2,5); W = zeros(2,numel(rg));
    for v = 0:1
        Sv = S; Sv.servo_pf = v; Q = zeros(NT,5);
        parfor tr = 1:NT
            L = sim_ctrl(1, Sv, make_trial(Sv, tr), struct());
            dv = ~all(isfinite(L.e(:))) || max(abs(L.e(:))) > 1;
            Q(tr,:) = [any(any(abs(L.e) >= Sv.RHO1)) dv 1e3*sum(sqrt(mean(L.e.^2,2))) max(max(abs(L.e)./Sv.RHO1)) 100*mean(L.sat)];
        end
        R(v+1,:) = [sum(Q(:,1)) sum(Q(:,2)) mean(Q(:,3)) max(Q(:,4)) mean(Q(:,5))];
        for j = 1:numel(rg)
            Sw = set_funnel(Sv, rg(j)*[1;1]); V = zeros(NW,1);
            parfor tr = 1:NW
                L = sim_ctrl(1, Sw, make_trial(Sw, 5000+tr), struct('aw',0));
                V(tr) = ~all(isfinite(L.e(:))) || any(any(abs(L.e) >= Sw.RHO1));
            end
            W(v+1,j) = sum(V);
        end
    end
    fid = fopen(fullfile(RESDIR,'servo_pf.txt'),'w');
    o2(fid, 'Servo P-term on delta*_k (current) vs on the filtered delta_f\n');
    o2(fid, '%-22s %6s %6s %10s %10s %8s\n', 'P-term reference', 'left', 'div.', 'RMSEsum', 'max|e|/rho', 'sat %');
    nm = {'delta*_k (current)', 'delta_f'};
    for v = 1:2, o2(fid, '%-22s %6d %6d %10.2f %10.3f %8.3f\n', nm{v}, R(v,1), R(v,2), R(v,3), R(v,4), R(v,5)); end
    o2(fid, '\nFixed funnel, trials (of %d) that left the funnel\n%-22s', NW, 'rho_inf'); o2(fid, '%7.3f', rg); o2(fid, '\n');
    for v = 1:2, o2(fid, '%-22s', nm{v}); o2(fid, '%7d', W(v,:)); o2(fid, '\n'); end
    fclose(fid);
end

function critical_width3(S, RESDIR)
    % Proposition 1 with the measurement model of the simulation (velocity
    % filter, zero-order hold) vs. the observed limits of critical_width2
    cfgs = critw2_cfgs(S); nc = size(cfgs,1); G = load(fullfile(RESDIR,'critical_width2.mat'));
    P0 = zeros(nc,1); P1 = P0;
    for i = 1:nc
        Si = apply_cfg(S, cfgs{i,3});
        Si.lin_meas = 0; P0(i) = predicted_width(Si, cfgs{i,2});
        Si.lin_meas = 1; P1(i) = predicted_width(Si, cfgs{i,2});
    end
    fid = fopen(fullfile(RESDIR,'critical_width3.txt'),'w');
    o2(fid, 'Narrowest funnel with the measurement model (velocity filter, ZOH delay)\n');
    o2(fid, '%-28s %9s %9s %16s %10s %10s\n', 'configuration', 'rho*', 'rho*_meas', 'observed', 'gap rho*', 'gap meas');
    for i = 1:nc
        lo = G.W(i) - 0.005;
        o2(fid, '%-28s %9.4f %9.4f    (%.3f, %.3f] %9.1f%% %9.1f%%\n', strrep(cfgs{i,1},'\',''), P0(i), P1(i), ...
            lo, G.W(i), 100*(lo/P0(i)-1), 100*(lo/P1(i)-1));
    end
    o2(fid, '(gap: lower end of the observed interval relative to the prediction)\n');
    fclose(fid);
end

function cert_diag(S)
    hfun = @(x) (1 + 2*x.*atanh(x))./(1 - x.^2).^2; mfun = @(x) 1 - 2*x.*atanh(x);
    rinf = S.rhoi(1); r0 = S.rho0(1); q2g = linspace(-0.8, 0.8, 5); mpg = [0 0.8 1.7];
    xb = 0.1; Hs = [(rinf/r0)^2, hfun(xb)]; Ms = [mfun(xb), 1];
    AV = {}; BV = {}; lab = {};
    for mp = mpg, for q2 = q2g
        M = robot_dynamics([0; q2], [0;0], S.P.m1, S.P.m2+mp, S.P);
        for a1 = 1:2, for b1 = 1:2, for a2 = 1:2, for b2 = 1:2
            A = lin_A_gf(S, 1, mp, rinf, [0; q2], [Hs(a1) Ms(b1); Hs(a2) Ms(b2)]);
            B = zeros(size(A,1), 2); B(3:4,:) = inv(M); AV{end+1} = A; BV{end+1} = B; %#ok<AGROW>
            lab{end+1} = sprintf('mp %.1f q2 %+.1f H %d%d m %d%d', mp, q2, a1, a2, b1, b2); %#ok<AGROW>
        end, end, end, end
    end, end
    ev = cellfun(@(A) max(real(eig(A))), AV);
    fprintf('vertices %d; max real eig: worst %.4f (%s), best %.4f\n', numel(AV), max(ev), lab{find(ev==max(ev),1)}, min(ev));
    fprintf('cond numbers of A: %.3g .. %.3g\n', min(cellfun(@cond, AV)), max(cellfun(@cond, AV)));
    % candidate: Lyapunov P of the mean vertex, checked at every vertex
    Am = zeros(size(AV{1})); for v = 1:numel(AV), Am = Am + AV{v}/numel(AV); end
    [T, ~] = balance(Am); Tm = diag(diag(T));
    for al = [0 0.25 1]
        P = lyap((Am + al/2*eye(size(Am))).', eye(size(Am))); P = (P+P.')/2;
        nn = cellfun(@(A) max(eig(A.'*P + P*A + al*P)), AV);
        fprintf('alpha %.2f: Lyapunov P of mean vertex, max eig(A''P+PA+aP) over vertices = %.3g (negative at %d of %d)\n', al, max(nn), sum(nn<0), numel(nn));
    end
    % one payload phase: all q2 and funnel vertices; with and without the rho_0 vertex
    for mpx = [0.8 1.5]
        for withlo = [0 1]
            ii = find(contains(lab, sprintf('mp %.1f', mpx)));
            if ~withlo, ii = ii(contains(lab(ii), 'H 22')); end
            nx = size(AV{1},1); setlmis([]); Pv = lmivar(1, [nx 1]);
            for v = ii, kk = newlmi; lmiterm([kk 1 1 Pv], 1, AV{v}, 's'); lmiterm([kk 1 1 0], 1e-6); end
            kk = newlmi; lmiterm([-kk 1 1 Pv], 1, 1); lmiterm([kk 1 1 0], 1);
            lm = getlmis; [tmin, ~] = feasp(lm, [0 300 1e9 0 1]);
            fprintf('phase CQLF mp %.1f, %d vertices (rho_0 vertex %d): tmin = %.3g\n', mpx, numel(ii), withlo, tmin);
        end
    end
    % plain common Lyapunov function A'P + PA < -eps I, P > I, for pairs of nearby vertices
    pairs = {[1 2], [1 3], [1 17], [1 81], [1 161]};    % m(xi) of joint 2; m of joint 1; q2 step; payload step; payload 1.7
    for k = 1:numel(pairs)
        ii = pairs{k}; nx = size(AV{1},1);
        setlmis([]); Pv = lmivar(1, [nx 1]);
        for v = ii, kk = newlmi; lmiterm([kk 1 1 Pv], 1, AV{v}, 's'); lmiterm([kk 1 1 0], 1e-6); end
        kk = newlmi; lmiterm([-kk 1 1 Pv], 1, 1); lmiterm([kk 1 1 0], 1);
        lm = getlmis; [tmin, ~] = feasp(lm, [0 300 1e9 0 1]);
        fprintf('plain CQLF %s vs %s: tmin = %.3g (feasible if < 0)\n', lab{ii(1)}, lab{ii(2)}, tmin);
    end
    % single vertex, and the rho_inf vertices only
    tic; P = cert_lmi(AV(1), BV(1), 0.25); fprintf('LMI 1 vertex: %s, %.1f s\n', mat2str(~isempty(P)), toc);
    P1 = lyap(AV{1}.', eye(size(Am))); fprintf('lyap of vertex 1, cond(P) = %.3g\n', cond(P1));
    hi = find(contains(lab, 'H 22')); lo = find(contains(lab, 'H 11'));
    for set_ = {hi, lo}
        ii = set_{1}; ii = ii(round(linspace(1, numel(ii), 6)));
        tic; P = cert_lmi(AV(ii), BV(ii), 0.25); fprintf('LMI 6 vertices of one stiffness: %s, %.1f s\n', mat2str(~isempty(P)), toc);
    end
    % LMI on 6 vertices with and without balancing
    idx = round(linspace(1, numel(AV), 6));
    for sc = 0:1
        if sc, Ts = Tm; else, Ts = eye(size(Am)); end
        AVs = cellfun(@(A) Ts\A*Ts, AV(idx), 'UniformOutput', false); BVs = cellfun(@(B) Ts\B, BV(idx), 'UniformOutput', false);
        tic; P = cert_lmi(AVs, BVs, 0.25); fprintf('LMI 6 vertices, balancing %d: %s, %.1f s\n', sc, mat2str(~isempty(P)), toc);
    end
end

function S = scale2(S, c, kp_, kv_)
    % two-factor scaling of the base gains (tuning2d_protocol.md); with
    % kp_ = kv_ = k it equals scale_gains(S, c, k)
    switch c
        case 1, S.k1 = kp_*S.k1; S.lam = kp_^2*S.lam; S.kap2 = kv_*S.kap2;
        case 2, S.Kp = kp_^2*S.Kp; S.Ki = kp_^3*S.Ki; S.Kd = kv_*S.Kd;
        case 3, S.c_smc = kp_*S.c_smc; S.Ks_smc = kv_^2*S.Ks_smc; S.phi_smc = kv_*S.phi_smc;
        case 4, S.k1_bs = kp_*S.k1_bs; S.k2_bs = kv_*S.k2_bs;
        case 5, S.c1_ft = kp_^S.alpha_ft*S.c1_ft; S.phi_ft = kp_^S.alpha_ft*S.phi_ft; S.Kr_ft = kv_^2*S.Kr_ft;
        case 6, S.K1p = kp_*S.K1p; S.K2p = kv_*S.K2p; S.kd_p = kv_*S.kd_p;
    end
    S.kappa(c) = 1;
end

function tune2d(S, names, RESDIR)
    % Two-factor gain tuning (protocol: results/tuning2d_protocol.md)
    kg = 2.^(-1:0.25:1.5); nk = numel(kg); NT = 10; CT = 1:6; nc = numel(CT);
    [cc, ip, iv, tt] = ndgrid(1:nc, 1:nk, 1:nk, 1:NT); cc = cc(:); ip = ip(:); iv = iv(:); tt = tt(:);
    Q = zeros(numel(cc), 4);
    parfor q = 1:numel(cc)
        c = CT(cc(q)); Sq = scale2(S, c, kg(ip(q)), kg(iv(q)));
        L = sim_ctrl(c, Sq, make_trial(Sq, 3000+tt(q)), struct());
        dv = ~all(isfinite(L.e(:))) || max(abs(L.e(:))) > 1;
        Q(q,:) = [rmse_sum(L), 100*mean(L.sat), any(any(abs(L.e) >= Sq.RHO1)), dv];
    end
    RM = zeros(nc,nk,nk); SM = RM; NV = RM; ND = RM;
    for i = 1:nc, for a = 1:nk, for b = 1:nk
        m = Q(cc==i & ip==a & iv==b, :);
        RM(i,a,b) = mean(m(:,1)); SM(i,a,b) = max(m(:,2)); NV(i,a,b) = sum(m(:,3)); ND(i,a,b) = sum(m(:,4));
    end, end, end
    SEL = zeros(nc,2,2); dropped = false(nc,1); RMIN = zeros(nc,2);
    for i = 1:nc
        ok0 = squeeze(NV(i,:,:)==0 & ND(i,:,:)==0); sm = squeeze(SM(i,:,:)); r = squeeze(RM(i,:,:));
        for rule = 1:2
            ok = ok0;
            if rule == 1
                if any(ok(:) & sm(:)==0), ok = ok & sm==0; else, dropped(i) = true; end
            end
            rr = r; rr(~ok) = Inf; [RMIN(i,rule), k] = min(rr(:)); [a, b] = ind2sub([nk nk], k);
            SEL(i,:,rule) = [kg(a) kg(b)];
        end
    end
    % Monte-Carlo evaluation with the gains of the main rule
    MC = 50; QM = zeros(MC, nc, 5);
    parfor tr = 1:MC
        TR = make_trial(S, tr); row = zeros(nc, 5);
        for i = 1:nc
            c = CT(i); Sq = scale2(S, c, SEL(i,1,1), SEL(i,2,1));
            L = sim_ctrl(c, Sq, TR, struct());
            dv = ~all(isfinite(L.e(:))) || max(abs(L.e(:))) > 1;
            lf = dv || any(any(abs(L.e) >= Sq.RHO1));
            row(i,:) = [lf, dv, rmse_sum(L), max(max(abs(L.e)./Sq.RHO1)), 100*mean(L.sat)];
        end
        QM(tr,:,:) = row;
    end
    save(fullfile(RESDIR,'tuning2d.mat'), 'kg','RM','SM','NV','ND','SEL','dropped','RMIN','QM','CT','NT');
    A1 = load(fullfile(RESDIR,'mc_results.mat'), 'A'); r1 = mean(A1.A.RMSE1 + A1.A.RMSE2, 1);
    fid = fopen(fullfile(RESDIR,'tuning2d.txt'),'w');
    o2(fid, 'Two-factor gain tuning (protocol in tuning2d_protocol.md), %d tuning trials per setting (seeds 3001-%d), 121 settings\n', NT, 3000+NT);
    o2(fid, '\n%-10s %26s %26s %22s\n', '', 'main rule: chi_p chi_v RMSE', 'no sat. rule: chi_p chi_v RMSE', 'one-factor (diag.) RMSE');
    for i = 1:nc
        c = CT(i); dg = arrayfun(@(a) RM(i,a,a), 1:nk); okd = arrayfun(@(a) NV(i,a,a)==0 && ND(i,a,a)==0, 1:nk);
        o2(fid, '%-10s %8.3f %6.3f %9.2f%s %8.3f %6.3f %9.2f %16s\n', names{c}, SEL(i,1,1), SEL(i,2,1), 1e3*RMIN(i,1), ...
            char('*'*dropped(i) + ' '*~dropped(i)), SEL(i,1,2), SEL(i,2,2), 1e3*RMIN(i,2), sprintf('%.2f', 1e3*min(dg(okd))));
    end
    o2(fid, '(* : no setting avoided saturation, saturation condition dropped; RMSE in mrad on the tuning trials)\n');
    o2(fid, '\nMonte-Carlo, %d trials (seeds 1-%d), gains of the main rule\n%-10s %6s %6s %12s %10s %10s %14s %12s\n', MC, MC, ...
        '', 'left', 'lost', 'RMSE [mrad]', 'margin', 'sat. %', 'Wilcoxon p', '1-D RMSE');
    a = squeeze(QM(:,1,:));
    for i = 1:nc
        m = squeeze(QM(:,i,:)); ok = m(:,2) == 0; p = NaN;
        if i > 1, okp = ok & a(:,2) == 0; if nnz(okp) > 5, p = signrank(a(okp,3), m(okp,3)); end, end
        o2(fid, '%-10s %6d %6d %12.1f %10.3f %10.3f %14.3g %12.1f\n', names{CT(i)}, sum(m(:,1)), sum(m(:,2)), ...
            1e3*mean(m(ok,3)), median(m(ok,4)), mean(m(:,5)), p, 1e3*r1(CT(i)));
    end
    rr = arrayfun(@(i) mean(QM(QM(:,i,2)==0, i, 3)), 1:nc); [~, o] = sort(rr);
    o2(fid, 'ranking (two-factor): %s\n', strjoin(names(CT(o)), ' < '));
    [~, o1] = sort(r1(CT)); o2(fid, 'ranking (one-factor, main study): %s\n', strjoin(names(CT(o1)), ' < '));
    fclose(fid);
end

function lpv_certificate(S, RESDIR)
    % Computable sufficient condition for the gains of the study, in the model
    % of Proposition 1 (linearization about the reference, continuous
    % transmission, no noise, no saturation), extended by
    %  - the nonlinearity of the funnel: incremental stiffness lam*h(xi)/rho^2
    %    and position gain k1*m(xi) for |xi_i| <= xib, any rho in [rho_inf, rho_0],
    %  - any configuration q2 in [-0.8, 0.8] rad, varying arbitrarily in time,
    %  - the payload schedule of the study, with +-12 % uncertainty per phase.
    % One Lyapunov function V_j = x'P_j x per payload phase j, with
    % A'P_j + P_j A + al P_j + (1/al) P_j B B' P_j <= 0 at all points of the
    % phase, gives dV_j/dt <= -al (V_j - ||w||^2) for a link-side torque input w.
    % At a switch, V_j <= mu V_i with mu = max eig(P_i^-1 P_j). With switches at
    % least T apart and q = mu exp(-al T) < 1, V <= mu c* ||w||^2 after the first
    % switch, c* = (1 - exp(-al T))/(1 - q), so |e_i| <= sqrt(mu c* t) ||w||,
    % t = max_j,i c_i' P_j^-1 c_i. P_j is computed by LMI on a subset of the
    % points and checked exactly on the full grid (cutting planes).
    hfun = @(x) (1 + 2*x.*atanh(x))./(1 - x.^2).^2; mfun = @(x) 1 - 2*x.*atanh(x);
    rinf = S.rhoi(1); r0 = S.rho0(1); Tdw = 3;
    q2g = linspace(-0.8, 0.8, 17); nomp = [0 0.8 1.5 1.1];
    xis = [0.1 0.2 0.3]; als = [0.05 0.1 0.2 0.5 1];
    plain = strcmp(getenv('CERT_PLAIN'),'1'); if plain, thr = 1e-12; else, thr = 1 - 1e-6; end
    if ~isempty(getenv('CERT_XI')), xis = str2num(getenv('CERT_XI')); end %#ok<ST2NM>
    fid = fopen(fullfile(RESDIR,'lpv_certificate.txt'),'w');
    o2(fid, 'Certificate for the gains of the study (multiple Lyapunov functions, one per payload phase), rho_inf = %.3f rad (%s)\n', rinf, datestr(now));
    o2(fid, 'check grid: q2 %d points in [-0.8, 0.8] rad; payload per phase: nominal x [0.88, 1.00, 1.12]; 16 funnel vertices per point (rho in [rho_inf, rho_0], |xi_i| <= xib)\n', numel(q2g));
    o2(fid, 'payload phases %s kg, switches at least %.0f s apart\n', mat2str(nomp), Tdw);
    o2(fid, '%6s %8s %8s %6s %10s %8s %12s %14s\n', 'xib', 'h(xib)', 'm(xib)', 'alpha', 'max mu', 'q', 'sqrt(mu c t)', 'd_cert [N m]');
    R = NaN(numel(xis), 5); PS = cell(numel(xis), 1);
    for ix = 1:numel(xis)
        xb = xis(ix); Hs = [(rinf/r0)^2, hfun(xb)]; Ms = [mfun(xb), 1];
        best = NaN(1,5); Pbest = {};
        for al = als
            Pj = cell(1,4); ok = true;
            for j = 1:4
                mps = unique(nomp(j)*[0.88 1 1.12]);
                [AV, BV, key] = cert_points(S, rinf, q2g, mps, Hs, Ms);
                sel = ismember(key(:,1), [1 numel(mps)]) & ismember(key(:,2), [1 ceil(numel(q2g)/2) numel(q2g)]);
                idx = find(sel); P = [];
                for it = 1:6
                    P = cert_lmi(AV(idx), BV(idx), al);
                    if isempty(P), break; end
                    sv = cert_check(P, AV, BV, al);
                    if all(sv >= thr), break; end
                    [~, o] = sort(sv); add = setdiff(o(1:min(8, numel(o))), idx);
                    if isempty(add) || it == 6, if ~(min(sv) > 0), P = []; end, break; end
                    idx = [idx(:); add(:)];
                end
                if isempty(P), fprintf('  xib %.2f alpha %.2f phase %d: no P (LMI infeasible or check failed after %d LMI points)\n', xb, al, j, numel(idx)); ok = false; break; end
                fprintf('  xib %.2f alpha %.2f phase %d: P found, %d LMI points, min s %.3g\n', xb, al, j, numel(idx), min(sv));
                if plain, Pj{j} = min(sv)*P; else, Pj{j} = min(1, min(sv))*P; end   % scaled so that the LMI holds at every point
            end
            if ~ok, continue; end
            mu = 1;
            for j = 1:3, mu = max(mu, max(real(eig(Pj{j} \ Pj{j+1})))); end
            q = mu*exp(-al*Tdw); fprintf('  xib %.2f alpha %.2f: mu %.3g, q %.3g\n', xb, al, mu, q); if q >= 1, continue; end
            cs = (1 - exp(-al*Tdw))/(1 - q);
            t = 0; nx = size(Pj{1},1);
            for j = 1:4, for i = 1:2, c = zeros(nx,1); c(i) = 1; t = max(t, c.'*(Pj{j}\c)); end, end
            g = sqrt(mu*cs*t); d = xb*rinf/g;
            if isnan(best(5)) || d > best(5), best = [al mu q g d]; Pbest = Pj; end
        end
        R(ix,:) = best; PS{ix} = Pbest;
        o2(fid, '%6.2f %8.3f %8.3f %6.2f %10.3g %8.3g %12.3g %14.3g\n', xb, Hs(2), Ms(1), best);
    end
    o2(fid, '(d_cert: largest link-side torque input, Euclidean norm, for which |e_i| <= xib*rho_inf is certified after the first payload switch; NaN: no certificate found)\n');
    o2(fid, 'for comparison: disturbance bound of Assumption 1(ii), d_bar = 3.68 N m\n');
    fclose(fid);
    save(fullfile(RESDIR,'lpv_certificate.mat'), 'R', 'PS', 'xis', 'als', 'q2g', 'nomp', 'Tdw');
end

function [AV, BV, key] = cert_points(S, rinf, q2g, mps, Hs, Ms)
    AV = {}; BV = {}; key = [];
    for im = 1:numel(mps)
        for iq = 1:numel(q2g)
            mp = mps(im); q2 = q2g(iq);
            M = robot_dynamics([0; q2], [0;0], S.P.m1, S.P.m2+mp, S.P);
            for a1 = 1:2, for b1 = 1:2, for a2 = 1:2, for b2 = 1:2
                A = lin_A_gf(S, 1, mp, rinf, [0; q2], [Hs(a1) Ms(b1); Hs(a2) Ms(b2)]);
                B = zeros(size(A,1), 2); B(3:4,:) = inv(M);
                AV{end+1} = A; BV{end+1} = B; key(end+1,:) = [im iq]; %#ok<AGROW>
            end, end, end, end
        end
    end
end

function P = cert_lmi(AV, BV, al)
    if strcmp(getenv('CERT_PLAIN'),'1'), P = cert_lmi_plain(AV, al); return; end
    % min t s.t. [A'P+PA+al P, PB; B'P, -al I] < 0 at the given points, [P c_i; c_i' t] > 0
    nx = size(AV{1},1); nw = size(BV{1},2);
    setlmis([]); Pv = lmivar(1, [nx 1]); T = lmivar(1, [1 1]);
    for v = 1:numel(AV)
        k = newlmi;
        lmiterm([k 1 1 Pv], 1, AV{v}, 's'); lmiterm([k 1 1 Pv], al, 1);
        lmiterm([k 1 2 Pv], 1, BV{v}); lmiterm([k 2 2 0], -al*eye(nw));
    end
    for i = 1:2
        c = zeros(nx,1); c(i) = 1; k = newlmi;
        lmiterm([-k 1 1 Pv], 1, 1); lmiterm([-k 1 2 0], c); lmiterm([-k 2 2 T], 1, 1);
    end
    lm = getlmis; nd = decnbr(lm); cv = zeros(nd,1);
    for j = 1:nd, [~, Tj] = defcx(lm, j, Pv, T); cv(j) = Tj; end
    try
        [copt, xopt] = mincx(lm, cv, [1e-4 300 0 0 1]);
    catch
        copt = []; xopt = [];
    end
    if isempty(copt), P = []; else, P = dec2mat(lm, xopt, Pv); P = (P+P.')/2; end
end

function P = cert_lmi_plain(AV, al)
    % decay-rate condition only: A'P + PA + al P < 0 at the given points, P > I;
    % the input bound for this P is then computed exactly by cert_check
    nx = size(AV{1},1); setlmis([]); Pv = lmivar(1, [nx 1]);
    for v = 1:numel(AV)
        k = newlmi; lmiterm([k 1 1 Pv], 1, AV{v}, 's'); lmiterm([k 1 1 Pv], al, 1);
    end
    k = newlmi; lmiterm([-k 1 1 Pv], 1, 1); lmiterm([k 1 1 0], 1);
    lm = getlmis; [tmin, xf] = feasp(lm, [0 300 1e9 0 1]);
    if tmin < 0, P = dec2mat(lm, xf, Pv); P = (P+P.')/2; else, P = []; end
end

function [sv, worst] = cert_check(P, AV, BV, al)
    % exact check at every point: largest s with A'P+PA+al P + (s/al) P B B' P <= 0
    % (s >= 1: the LMI holds there; 0 < s < 1: it holds for the scaled P/... with
    % a smaller ellipsoid bound; s <= 0: the point is not covered)
    sv = zeros(numel(AV),1);
    for v = 1:numel(AV)
        N = AV{v}.'*P + P*AV{v} + al*P; N = (N+N.')/2;
        if max(eig(N)) >= 0, sv(v) = -1; continue; end
        Lc = chol(-N, 'lower'); G = Lc \ (P*BV{v}); sv(v) = al/max(eig(G*G.'));
    end
    [~, worst] = min(sv);
end

function fallback_test(S, RESDIR)
    % Switch to PID+AW when the widening reaches its bound (protocol:
    % results/fallback_protocol.md): the 12 conditions and seeds of the
    % disturbance stress test, and a nominal check on the Monte-Carlo seeds.
    amps = [2.5 5 10 15 20 30]; durs = [0.05 1.0]; dnames = {'Pulse','Step'};
    conds = cell(0,3);
    for d = 1:2, for a = amps, conds(end+1,:) = {sprintf('%s %4.1f Nm', dnames{d}, a), a, durs(d)}; end, end %#ok<AGROW>
    runs = {1, 'Proposed'; 9, 'Prop. + fallback'; 2, 'PID+AW'};
    NT = 20; nc = size(conds,1); nr = size(runs,1);
    QA = zeros(nc, NT, nr, 6);     % left, lost stability, peak, RMSE, switched, switch time after onset
    for ic = 1:nc
        Sc = S; Sc.dp_amp = conds{ic,2}; Sc.dp_dur = conds{ic,3};
        Q = zeros(NT, nr, 6);
        parfor tr = 1:NT
            TR = make_trial(Sc, 6000+tr); row = zeros(nr, 6);
            for r = 1:nr
                L = sim_ctrl(runs{r,1}, Sc, TR, struct());
                dv = ~all(isfinite(L.e(:))) || max(abs(L.e(:))) > 1;
                lf = dv || any(any(abs(L.e) >= Sc.RHO1));
                pk = max(max(abs(L.e)./Sc.RHO1)); if ~isfinite(pk), pk = Inf; end
                sw = L.fb_k > 0; dl = NaN; if sw, dl = Sc.t(L.fb_k) - TR.dp_t0; end
                row(r,:) = [lf, dv, pk, rmse_sum(L), sw, dl];
            end
            Q(tr,:,:) = row;
        end
        QA(ic,:,:,:) = Q;
        fprintf('  fallback: %s done\n', conds{ic,1});
    end
    MCn = 50; D = zeros(MCn,3);
    parfor tr = 1:MCn
        TR = make_trial(S, tr);
        L1 = sim_ctrl(1, S, TR, struct()); L9 = sim_ctrl(9, S, TR, struct());
        D(tr,:) = [L9.fb_k > 0, abs(rmse_sum(L9) - rmse_sum(L1)), max(abs(L9.e(:) - L1.e(:)))];
    end
    save(fullfile(RESDIR,'fallback_results.mat'), 'QA', 'conds', 'runs', 'NT', 'D');
    fid = fopen(fullfile(RESDIR,'fallback.txt'),'w');
    o2(fid, 'Switch to PID+AW when the widening reaches its bound (protocol in fallback_protocol.md), %d trials per condition, seeds 6001-%d\n', NT, 6000+NT);
    lbl = {'left the funnel (trials)', 'lost stability (trials)', 'median peak max|e|/rho', 'RMSE sum, kept trials [mrad]'};
    for k = 1:4
        o2(fid, '\n%s\n%-16s', lbl{k}, ''); o2(fid, '%18s', runs{:,2}); o2(fid, '\n');
        for ic = 1:nc
            o2(fid, '%-16s', conds{ic,1});
            for r = 1:nr
                m = squeeze(QA(ic,:,r,:));
                switch k
                    case {1,2}, o2(fid, '%18d', sum(m(:,k)));
                    case 3, o2(fid, '%18.2f', median(m(:,3)));
                    case 4, ok = m(:,2) == 0; v = NaN; if any(ok), v = 1e3*mean(m(ok,4)); end, o2(fid, '%18.1f', v);
                end
            end
            o2(fid, '\n');
        end
    end
    o2(fid, '\nSwitched controller: trials that switched, median switching time after the onset of the disturbance [s]\n');
    for ic = 1:nc
        m = squeeze(QA(ic,:,2,:)); sw = m(:,5) > 0; v = NaN; if any(sw), v = median(m(sw,6)); end
        o2(fid, '%-16s %6d %10.3f\n', conds{ic,1}, sum(sw), v);
    end
    pairs = [2 3; 2 1]; plbl = {'fallback vs PID+AW', 'fallback vs Proposed'};
    for kk = 1:2
        o2(fid, '\nExact McNemar test (two-sided), %s; b/c p: b = trials only the switched controller failed, c = trials only the other failed\n%-16s%24s%24s\n', ...
            lbl{kk}, '', plbl{:});
        for ic = 1:nc
            o2(fid, '%-16s', conds{ic,1});
            for pp = 1:2
                a1 = QA(ic,:,pairs(pp,1),kk) > 0; ar = QA(ic,:,pairs(pp,2),kk) > 0;
                b = sum(a1 & ~ar); c = sum(~a1 & ar);
                if b + c == 0, p = 1; else, p = min(1, 2*binocdf(min(b,c), b+c, 0.5)); end
                o2(fid, '%24s', sprintf('%d/%d p=%.3g', b, c, p));
            end
            o2(fid, '\n');
        end
    end
    o2(fid, '\nNominal check, %d Monte-Carlo trials (seeds 1-%d): switches %d, max |RMSE difference| %.3g mrad, max |e difference| %.3g rad\n', ...
        MCn, MCn, sum(D(:,1)), 1e3*max(D(:,2)), max(D(:,3)));
    fclose(fid);
end

function critical_width4(S, RESDIR, stage)
    % Narrowest funnel, four further configurations (protocol:
    % results/critical_width4_protocol.md). stage 'pred': predictions only,
    % written before any simulation; stage 'grid': fixed-funnel simulations.
    cfgs = {'Proposed, lag 8 ms', 1, struct('tau_lp',0.008); 'Proposed, lag 2 ms', 1, struct('tau_lp',0.002); ...
            'Proposed, \omega_f = 100', 1, struct('wf',100); 'Proposed, \kappa = 30', 1, struct('kap2',30)};
    nc = size(cfgs,1); NT = 10; rg = 0.020:0.005:0.150;
    if strcmp(stage,'pred')
        P1 = zeros(nc,1); PM = P1;
        for i = 1:nc
            Si = apply_cfg(S, cfgs{i,3}); P1(i) = predicted_width(Si, cfgs{i,2});
            Si.lin_meas = 1; PM(i) = predicted_width(Si, cfgs{i,2});
        end
        save(fullfile(RESDIR,'critical_width4_pred.mat'), 'P1', 'PM', 'cfgs');
        fid = fopen(fullfile(RESDIR,'critical_width4_pred.txt'),'w');
        o2(fid, 'Narrowest funnel, four further configurations: predictions, computed before the grid simulations (%s)\n', datestr(now));
        o2(fid, '%-28s %9s %11s\n', 'configuration', 'rho*', 'rho*_meas');
        for i = 1:nc, o2(fid, '%-28s %9.4f %11.4f\n', strrep(cfgs{i,1},'\',''), P1(i), PM(i)); end
        fclose(fid); return
    end
    PR = load(fullfile(RESDIR,'critical_width4_pred.mat'));
    [ii, jj, tt] = ndgrid(1:nc, 1:numel(rg), 1:NT); ii = ii(:); jj = jj(:); tt = tt(:);
    V = zeros(numel(ii),1);
    parfor q = 1:numel(ii)
        Sq = set_funnel(apply_cfg(S, cfgs{ii(q),3}), rg(jj(q))*[1;1]);
        L = sim_ctrl(cfgs{ii(q),2}, Sq, make_trial(Sq, 5000+tt(q)), struct('aw',0));
        V(q) = ~all(isfinite(L.e(:))) || any(any(abs(L.e) >= Sq.RHO1));
    end
    OUT = zeros(nc, numel(rg));
    for i = 1:nc, for j = 1:numel(rg), OUT(i,j) = sum(V(ii==i & jj==j)); end, end
    W = NaN(nc,1); CA = false(nc,1); CB = false(nc,1);
    for i = 1:nc
        j = find(cumsum(OUT(i,end:-1:1)) > 0, 1);       % first failing width, counted from the widest
        if isempty(j), W(i) = rg(1); elseif j > 1, W(i) = rg(end-j+2); end
        CA(i) = all(OUT(i, rg < PR.P1(i)) == NT);
        CB(i) = all(OUT(i, rg >= 1.4*PR.P1(i) - 1e-12) == 0);
    end
    save(fullfile(RESDIR,'critical_width4.mat'), 'OUT', 'rg', 'cfgs', 'NT', 'W', 'CA', 'CB', 'PR');
    fid = fopen(fullfile(RESDIR,'critical_width4.txt'),'w');
    o2(fid, 'Narrowest funnel, four further configurations (protocol in critical_width4_protocol.md); fixed funnel, seeds 5001-%d\n', 5000+NT);
    o2(fid, 'Trials (of %d) that left the funnel\n%-26s', NT, 'rho_inf'); o2(fid, '%6.3f', rg); o2(fid, '\n');
    for i = 1:nc, o2(fid, '%-26s', strrep(cfgs{i,1},'\','')); o2(fid, '%6d', OUT(i,:)); o2(fid, '\n'); end
    o2(fid, '\n%-26s %9s %16s %9s %5s %5s\n', 'configuration', 'rho*', 'observed', 'gap', '(a)', '(b)');
    for i = 1:nc
        o2(fid, '%-26s %9.4f    (%.3f, %.3f] %8.1f%% %5d %5d\n', strrep(cfgs{i,1},'\',''), PR.P1(i), W(i)-0.005, W(i), ...
            100*((W(i)-0.005)/PR.P1(i)-1), CA(i), CB(i));
    end
    o2(fid, '(a): all trials leave the funnel at every width below rho*; (b): no trial leaves it at 1.4 rho* or wider\n');
    o2(fid, '(gap: lower end of the observed interval relative to the prediction)\n');
    fclose(fid);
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
    Pt.K1 = S.cond_K*Pt.K1; Pt.K2 = S.cond_K*Pt.K2;     % robustness test (nominal: 1)
    TR.Pt = Pt; TR.pl = pl;
    TR.MP = S.cond_mp*pl*S.mp_nom(S.t);
    TR.TD = zeros(2,S.N);
    for i = 1:3, TR.TD = TR.TD + (damp/3)*sin(2*pi*S.dist_freqs(i)*S.t+ph(i)).*[1;1]; end
    if S.dp_amp > 0                          % disturbance stress test: separate stream, other draws unchanged
        rp = RandStream('mt19937ar','Seed',seed+777);
        sg = 2*(rand(rp,2,1) > 0.5) - 1; t0 = 4 + 6*rand(rp);
        TR.TD = TR.TD + S.dp_amp*sg.*(S.t >= t0 & S.t < t0 + S.dp_dur);
        TR.dp_t0 = t0; TR.dp_sg = sg;
    end
    TR.x0 = [0.08;-0.08;0;0;0.08;-0.08;0;0]+0.02*(2*rand(rs,8,1)-1);
    TR.x0(5:6) = TR.x0(1:2);                 % motors start aligned with links
    TR.NQ  = S.qn*randn(rs,2,S.N);  TR.NVQ  = S.vqn*randn(rs,2,S.N);
    TR.NTH = S.thn*randn(rs,2,S.N); TR.NVTH = S.vthn*randn(rs,2,S.N);
end

function L = sim_ctrl(c, S, TR, opt)
    % opt: overrides d1 / trig ('abs'|'rel') / et_eps0 for the sweep
    warning('off','MATLAB:nearlySingularMatrix'); warning('off','MATLAB:singularMatrix');  % diverged runs
    warning('off','MATLAB:illConditionedMatrix');
    if c == 9                                    % proposed + fallback: gains of both controllers
        S = scale_gains(scale_gains(S, 1, S.kappa(1)), 2, S.kappa(2));
    else
        S = scale_gains(S, c, S.kappa(c));       % gains of the tuning protocol
    end
    d1 = S.d1; if isfield(opt,'d1'), d1 = opt.d1; end
    eps0 = S.et_eps0; if isfield(opt,'et_eps0'), eps0 = opt.et_eps0; end
    trig = 'none';
    if c==1 || c==7 || c==9, trig = 'abs'; end
    if c==6, trig = 'rel'; end
    if isfield(opt,'trig'), trig = opt.trig; end
    if ~isempty(getenv('FORCE_TRIG')), trig = getenv('FORCE_TRIG'); end
    % widening funnel (proposed controller and its ablation): rho_a = rho + eta,
    % eta' = -aw_a (1 - xi^2) eta + aw_b max(0, |u| - aw_thr*umax), with u the
    % drive command of the previous sample. eta stays exactly zero while no
    % drive command exceeds aw_thr*umax; opt.aw = 0 gives the fixed funnel.
    aw = (c==1 || c==7 || c==9) && S.aw; if isfield(opt,'aw'), aw = aw && opt.aw; end
    if isfield(opt,'aw_b'), S.aw_b = opt.aw_b; end
    if isfield(opt,'aw_thr'), S.aw_thr = opt.aw_thr; end
    if isfield(opt,'aw_a'), S.aw_a = opt.aw_a; end
    if isfield(opt,'aw_cap'), S.aw_cap = opt.aw_cap; end
    if isfield(opt,'aw_mode'), S.aw_mode = opt.aw_mode; end
    eta = zeros(2,1); deta = zeros(2,1); uprev = zeros(2,1);
    N = S.N; Ts = S.Ts; P = S.P; Pt = TR.Pt;
    X = zeros(8,N); X(:,1) = TR.x0;
    dly = S.delay_n; if dly > 0, HT = zeros(2,N); HA = HT; HK = HT; end
    L.e = zeros(2,N); L.ua = zeros(2,N); L.uc = zeros(2,N);
    L.eps1 = zeros(2,N); L.epsz = zeros(2,N); L.xi1 = zeros(2,N);
    L.mph = zeros(1,N); L.Kh = zeros(2,N); L.trig = false(1,N); L.sat = false(1,N);
    L.inner = zeros(1,N); L.kdrift = zeros(1,N); L.trigK = false(1,N);
    L.chi = zeros(2,N); L.du = zeros(2,N);
    vqf = TR.x0(3:4); uf = zeros(2,1); th_h = zeros(2,1); aq_h = zeros(2,1); K_h = S.K0;
    df = zeros(2,1); dfd = zeros(2,1);
    mph = 0; Kh = S.K0; ei = zeros(2,1);
    fb_on = false; L.fb_k = 0;               % c = 9: switched to PID+AW (permanently) at sample fb_k
    for k = 1:N-1
        tk = S.t(k); x = X(:,k); first = (k==1);
        qd = S.QD(:,k); dqd = S.DQD(:,k); ddqd = S.DDQD(:,k);
        qm = x(1:2)+TR.NQ(:,k); dqm = x(3:4)+TR.NVQ(:,k);
        thm = x(5:6)+TR.NTH(:,k); dthm = x(7:8)+TR.NVTH(:,k);
        if S.q_enc > 0, qm = S.q_enc*round(qm/S.q_enc); thm = S.q_enc*round(thm/S.q_enc); end   % encoders
        vqf = (1-S.lp_v)*vqf + S.lp_v*dqm; dq = vqf;
        e = qm-qd; de = dq-dqd; r1 = S.RHO1(:,k); dr1 = S.DRHO1(:,k);
        m2u = P.m2; Ku = S.K0; custom = false;
        cl = c; if c == 9, cl = 1 + fb_on; end      % c = 9: proposed until the switch, then PID+AW
        switch cl
            case {1,7}   % ---- proposed: PPC backstepping at torque level (Slotine-Li form) ----
                ra = r1 + eta;                                     % widened funnel (= rho if eta = 0)
                xi1 = clampxi(e./ra); eps1 = atanh(xi1); R1 = 1./(ra.*(1-xi1.^2));
                if aw                                              % widening rate
                    ex = max(0, abs(uprev) - S.aw_thr*S.umax);     % excess of the drive command
                    if strcmp(S.aw_mode,'rel')                     % relative rate, at most aw_b
                        deta = -S.aw_a*(1-xi1.^2).*eta + S.aw_b*ra.*min(1, ex/S.umax);
                    else                                           % proportional to the excess
                        deta = -S.aw_a*(1-xi1.^2).*eta + S.aw_b*ex;
                    end
                end
                dra = dr1 + deta;
                zeta1 = xi1.*dr1; gx = (1-xi1.^2).*eps1;           % R^{-1} eps = rho_a*g(xi)
                alpha = dqd + zeta1 - S.k1.*ra.*gx;                % virtual velocity (7)
                dxi1 = (de - xi1.*dra)./ra;                        % exact derivative of alpha
                dalpha = ddqd + dxi1.*dr1 + xi1.*S.DDRHO1(:,k) ...
                         - S.k1.*(dra.*gx + ra.*(1-2*xi1.*eps1).*dxi1);
                z = dq - alpha;                                    % velocity error (9)
                [Mh,Ch,Gh] = robot_dynamics(qm,dq,P.m1,P.m2+mph,P);
                tau_fb = -S.lam.*R1.*eps1 - S.kap2*(Mh*z);         % feedback torque, K2 = kap2*Mhat
                tau_s = Mh*dalpha + Ch*alpha + Gh + S.B0.*dq + tau_fb;   % tau* (10)
                a_q = dalpha + Mh\tau_fb;
                if cl==1                                           % adaptation (11)
                    Yp = payload_reg(qm,dq,dalpha,alpha,P);
                    mph = mph + Ts*(-S.gam_m*(Yp.'*z) - S.sig*mph);
                    mph = min(max(mph,S.mp_lo),S.mp_hi);
                    Kh = Kh + Ts*(S.Gam_K.*(tau_s./Kh).*z - S.sig*(Kh-S.K0));
                    Kh = min(max(Kh,S.K_lo),S.K_hi);
                end
                L.chi(:,k) = eta;
                eta = min(S.aw_cap*S.rhoi, max(0, eta + Ts*deta)); % widening state, at most aw_cap*rho_inf
                if c == 9 && any(eta >= S.aw_cap*S.rhoi)           % widening at its bound: fall back
                    fb_on = true; L.fb_k = k;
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
            case 8       % ---- model-free PPC (Psomopoulou et al. 2015), link side ----
                xi8 = clampxi(e./r1); eps8 = atanh(xi8); Ps8 = 1./(r1.*(1-xi8.^2));
                vq = -S.kq_mf.*(Ps8 + 1./Ps8).*eps8;               % intermediate velocity, their (12)
                rv = (S.rv0_mf-S.rvi_mf).*exp(-S.lv_mf*tk) + S.rvi_mf;
                xiv = clampxi((dq - vq)./rv); epsv = atanh(xiv);
                dlt = -S.kv_mf.*epsv./(rv.*(1-xiv.^2));            % deflection set-point, their (11)
                tau_s = S.K0.*dlt; a_q = zeros(2,1); Ku = S.K0; custom = true;
                L.eps1(:,k) = eps8;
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
        if c == 9 && fb_on, fireT = true; end            % after the switch: PID+AW transmits every sample
        fire = first || fireT || fireK;
        L.trigK(k) = fireK && ~fireT && ~first;                 % event caused by the guard only
        if fire, th_h = tau_s; aq_h = a_q; K_h = Ku; L.trig(k) = true; end
        if dly > 0                               % network delay: a packet reaches the drives dly samples later
            HT(:,k) = th_h; HA(:,k) = aq_h; HK(:,k) = K_h; kk = max(1, k-dly);
            th_d = HT(:,kk); aq_d = HA(:,kk); K_d = HK(:,kk);
        else
            th_d = th_h; aq_d = aq_h; K_d = K_h;
        end
        % ---- local joint-drive servo (runs every sample on local sensors) ----
        dstar = th_d./K_d; thstar = qm + dstar;          % desired deflection / motor angle
        if first, df = dstar; dfd = zeros(2,1); end
        dfdd = S.wf^2*(dstar-df) - 2*S.wf*dfd;           % 2nd-order command filter
        if S.servo_pf, pref = qm + df; else, pref = thstar; end
        u = K_d.*(thm-qm) + S.Bm.*dthm + S.Jm.*(aq_d + dfdd - S.kp*(thm-pref) - S.kv*(dthm-dq-dfd));
        df = df + Ts*dfd; dfd = dfd + Ts*dfdd;
        L.inner(k) = norm(thm-thstar);
        % ---- saturation and actuator ----
        uc = min(S.umax,max(-S.umax,u)); L.sat(k) = any(abs(u)>S.umax);
        if S.q_dac > 0, uc = S.q_dac*round(uc/S.q_dac); end   % torque-command resolution
        L.du(:,k) = u - uc; uprev = u;           % drive command, reported with the measurements
        uf = uf + (Ts/S.tau_lp)*(uc-uf);
        L.uc(:,k) = uc; L.ua(:,k) = uf; L.mph(k) = mph; L.Kh(:,k) = Kh;
        L.e(:,k) = x(1:2)-qd; L.xi1(:,k) = L.e(:,k)./r1;
        X(:,k+1) = rk4_flex(x, uf, Ts, Pt, TR.MP(k), TR.TD(:,k));
    end
    L.e(:,N) = X(1:2,N)-S.QD(:,N); L.xi1(:,N) = L.e(:,N)./S.RHO1(:,N);
    L.ua(:,N) = L.ua(:,N-1); L.uc(:,N) = L.uc(:,N-1); L.mph(N) = mph; L.Kh(:,N) = Kh;
    L.eps1(:,N) = L.eps1(:,N-1); L.epsz(:,N) = L.epsz(:,N-1); L.inner(N) = L.inner(N-1);
    L.chi(:,N) = eta;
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
    for c = [1:6 8]
        Sc = scale_gains(S, c, S.kappa(c)); v = @(x) sprintf('%.4g/%.4g', x(1), x(2));
        switch c
            case 1, g = sprintf('k1=%s kap2=%.4g lam=%s', v(Sc.k1), Sc.kap2, v(Sc.lam));
            case 2, g = sprintf('KP=%s KD=%s KI=%s', v(diag(Sc.Kp)), v(diag(Sc.Kd)), v(diag(Sc.Ki)));
            case 3, g = sprintf('c=%s ks=%s phi=%.4g', v(Sc.c_smc), v(Sc.Ks_smc), Sc.phi_smc);
            case 4, g = sprintf('k1=%s k2=%s', v(Sc.k1_bs), v(Sc.k2_bs));
            case 5, g = sprintf('c1=%s c2=%s kr=%s phi=%.4g', v(Sc.c1_ft), v(Sc.c2_ft), v(Sc.Kr_ft), Sc.phi_ft);
            case 6, g = sprintf('K1=%s K2=%s kd=%.4g', v(Sc.K1p), v(Sc.K2p), Sc.kd_p);
            case 8, g = sprintf('kq=%s kv=%s rho_v=%s->%s (kappa_2=%.4f)', v(Sc.kq_mf), v(Sc.kv_mf), ...
                                v(Sc.rv0_mf), v(Sc.rvi_mf), S.kappa_mf2);
        end
        o2(fid, '  %-10s kappa=%.4f  %s\n', names{c}, S.kappa(c), g);
    end
    o2(fid, '  widening funnel (%s): a=%.3g 1/s, b=%.3g, threshold %.2f umax, cap %.3g x rho_inf\n', ...
        S.aw_mode, S.aw_a, S.aw_b, S.aw_thr, S.aw_cap);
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
    ok = isfinite(a) & isfinite(b); a = a(ok); b = b(ok); d = a-b;
    if numel(d) < 5, p = NaN; elseif all(abs(d) < 1e-12), p = 1; else, p = signrank(a,b); end
end

function make_figures(S, L, TR, A, names, SW, FIGDIR, rho_grid, FV, FR, FS, swnames)
    set(groot,'defaultAxesFontSize',8,'defaultTextFontSize',8,'defaultLineLineWidth',1.1, ...
        'defaultAxesFontName','Helvetica','defaultLegendFontSize',8,'defaultAxesTickDir','out');
    % one colour + line style per controller (readable in greyscale)
    col = [0.00 0.27 0.70; 0.80 0.10 0.10; 0.05 0.55 0.25; 0.85 0.45 0.00; ...
           0.45 0.20 0.75; 0.00 0.60 0.70; 0.35 0.35 0.35; 0.55 0.35 0.15];
    ls  = {'-','--','-.',':','--','-.',':','-'};
    lw  = [1.6 1.0 1.0 1.2 1.0 1.2 1.0 1.0];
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
    bx = 1:6; lab = {'Prop.','PID','SMC','BS','NFTSMC','ET-PPC'};
    if size(A.RMSE1,2) >= 8 && median(A.RMSE1(:,8)+A.RMSE2(:,8)) < 0.1   % model-free PPC, if it stayed bounded
        bx = [bx 8]; lab = [lab {'MF-PPC'}];
    end
    short = reordercats(categorical(lab), lab);
    mm = {A.RMSE1+A.RMSE2,'(a) RMSE_{sum} (rad)'; A.CHAT,'(b) Chattering (N m/s)';
          A.PVIOL,'(c) Funnel violation (%)'; A.ITAE,'(d) ITAE (rad s^2)';
          A.EFF/1e3,'(e) Effort (10^3 N^2m^2s)'; A.STEP*1e3,'(f) Step peak (mrad)'};
    for i = 1:6
        nexttile(tl); hold on; box on; grid on;
        for k = 1:numel(bx)
            c = bx(k);
            boxchart(repmat(short(k),size(mm{i,1},1),1), mm{i,1}(:,c), ...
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
    f = newfig(W2, 8.4);
    tl = tiledlayout(f,1,3,'TileSpacing','compact','Padding','compact');
    if nargin < 12, swnames = {'Proposed','PID+AW','SMC','BS','NFTSMC','ET-PPC','No adapt.'}; end
    lab7 = strrep(swnames, 'Prop., fixed funnel', 'Prop., fixed');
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
                if i==2 && v >= 1e4, s = '>10^4'; end        % diverged trials
                if i~=2, bad = v > 0; else, bad = v > 100; end
                fw = 'normal'; if bad, fw = 'bold'; end
                tc = 'k'; if (log10(max(v,1e-3))-lo)/(hi-lo) > 0.5, tc = 'w'; end
                text(ax, c, r, s, 'HorizontalAlignment','center','FontSize',7.5,'FontWeight',fw,'Color',tc);
            end
        end
        set(ax,'XTick',1:numel(rho_grid),'XTickLabel',compose('%.2f',rho_grid), ...
            'YTick',1:numel(lab7),'YTickLabel',lab7,'TickLength',[0 0]);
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
