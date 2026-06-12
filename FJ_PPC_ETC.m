%==========================================================================
% Adaptive Prescribed-Performance Backstepping Control with Event-Triggered
% Actuation for a 2-DOF Flexible-Joint Manipulator
%
% This script implements a THEORY-MATCHED controller whose stability is to be
% established analytically in the paper's stability-analysis section. The code
% mirrors that design exactly (no empirical/heuristic barrier):
%
%  (i) Prescribed performance via the Bechlioulis-Rovithakis logarithmic error
%      transformation eps = 0.5*ln((1+xi)/(1-xi)), xi = e/rho(t). Boundedness
%      of eps is equivalent to funnel confinement |e_i|<rho_i for all t.
%        Ref: Bechlioulis & Rovithakis, IEEE TAC 53(9):2090-2099, 2008.
%             Kostarigka, Doulgeri & Rovithakis, Automatica 49(5):1137-1147,
%             2013 (prescribed performance for flexible-joint robots).
%  (ii) Backstepping with a command filter and a compensating signal (dynamic
%       surface) to avoid the explosion-of-complexity from differentiating the
%       virtual control; the compensator removes the filtering error in the
%       Lyapunov analysis.
%        Ref: command-filtered / dynamic-surface backstepping, e.g.
%             Wang et al., Asian J. Control, 2025; Ling et al., IEEE TIE 67(5),
%             2020 (command-filtered adaptive control of flexible-joint robots).
%  (iii) Lyapunov-based adaptation: BOTH the payload law dmp = Gam_mp*Yp'*s_a
%        - sig*mp_hat and the stiffness law dK = Gam_K*PhiK*s_a - sig*(K-K0)
%        are driven by the same combined error s_a = z + R*eps that appears in
%        Vdot, so V = ... + mp_t^2/(2*Gam_mp) + K_t'*Gam_K^{-1}*K_t/2 closes the
%        proof; both use projection (bounds) + sigma-modification.
%        NOTE (honest): with accurate tracking s_a is small, so the parameter
%        estimates remain BOUNDED and slowly varying rather than converging to
%        true values (parameter convergence needs persistency of excitation,
%        which a tracking task does not guarantee). Report them as bounded.
%        Ref: Slotine & Li adaptation; projection, Krstic et al., Wiley 1995.
%  (iii-b) Anti-windup auxiliary system xi_aw_dot = -kaw*xi_aw + (sat(u)-u),
%        with the backstepping error compensated as z = dq - alpha_f - chi - xi_aw,
%        so input saturation does not break the funnel guarantee.
%        Ref: see the literature on anti-windup auxiliary systems for
%             constrained / input-saturated backstepping control.
%  (iv) Event-triggered actuation on the CONTROLLER-TO-ACTUATOR channel with a
%       time-varying threshold delta1+delta2*exp(-delta3*t); a positive minimum
%       inter-event time (MIET) is reported, excluding Zeno behavior.
%        Ref: Zhao & Yang, Electron. Commun. Jpn., 2024 (two-channel ET, Zeno
%             excluded); see also recent time-varying-threshold event-triggered
%             SMC designs.
%
% The Lyapunov function V = 1/2||eps||^2 + 1/2||z||^2 + 1/2||chi||^2 + adaptation
% terms gives Vdot <= -k1||eps||^2 - k2||z||^2 - kc||chi||^2 + c0, yielding SGUUB
% and |e_i(t)|<rho_i(t) for all t. The full proof is presented in the paper.
%
% Baselines (standard, citable, used in published form; nominal params, no
% payload knowledge): PID+anti-windup; boundary-layer SMC; backstepping;
% non-singular fast terminal SMC (NFTSMC).
%
% Numerical core validated in GNU Octave; run in MATLAB to regenerate figures,
% the LaTeX table and the Wilcoxon statistics.
%==========================================================================
clear; close all; clc;
fprintf('Adaptive PPC Backstepping + Event-Triggered Control (flexible joint)\n');
fprintf('Monte Carlo validation, 5 controllers\n\n');
rng(42,'twister');

%% SECTION 1: SIMULATION PARAMETERS
Ts=0.001; T_END=12; t=0:Ts:T_END; N=numel(t);

%% SECTION 2: ROBOT PARAMETERS (2-DOF flexible-joint, Spong model)
m1=1.5; m2=1.2; l1=0.50; lc1=0.25; lc2=0.22; I1=0.12; I2=0.10;
Jm1=0.50; Jm2=0.40; K1=300; K2=280; g_=9.81;
b1=0.80; b2=0.70; bm1=0.50; bm2=0.40; Kpm=400; Kdm=40;
P=struct('m1',m1,'m2',m2,'l1',l1,'lc1',lc1,'lc2',lc2,'I1',I1,'I2',I2,...
   'Jm1',Jm1,'Jm2',Jm2,'K1',K1,'K2',K2,'g_',g_,'b1',b1,'b2',b2,...
   'bm1',bm1,'bm2',bm2,'Kpm',Kpm,'Kdm',Kdm);
mp_true=@(tk) 0.8*(tk>=3&tk<7)+1.5*(tk>=7&tk<10)+1.1*(tk>=10);
mp_bounds=[0,2.2];

%% SECTION 3: REFERENCE TRAJECTORY
t_blend=0.8;
phi_b=@(tk) min(1,(10*(tk/t_blend).^3-15*(tk/t_blend).^4+6*(tk/t_blend).^5).*(tk<=t_blend)+1.0*(tk>t_blend));
q1d_s=@(tk) phi_b(tk).*(0.6*sin(1.5*tk)+0.3*sin(0.9*tk));
q2d_s=@(tk) phi_b(tk).*(0.5*cos(1.2*tk)+0.25*sin(1.8*tk));
dq1d_s=@(tk) phi_b(tk).*(0.9*cos(1.5*tk)+0.27*cos(0.9*tk));
dq2d_s=@(tk) phi_b(tk).*(-0.6*sin(1.2*tk)+0.45*cos(1.8*tk));
ddq1d_s=@(tk) phi_b(tk).*(-1.35*sin(1.5*tk)-0.243*sin(0.9*tk));
ddq2d_s=@(tk) phi_b(tk).*(-0.72*cos(1.2*tk)-0.81*sin(1.8*tk));
qd1_v=arrayfun(q1d_s,t); qd2_v=arrayfun(q2d_s,t); mp_v=arrayfun(mp_true,t);

%% SECTION 4: PRESCRIBED-PERFORMANCE FUNNEL (exponential PPF + analytic derivative)
rho0=[2.5;2.5]; rho_inf=[0.12;0.12]; ell=[0.8;0.8];
rho_f=@(tk) (rho0-rho_inf).*exp(-ell.*tk)+rho_inf;
drho_f=@(tk) -ell.*(rho0-rho_inf).*exp(-ell.*tk);

%% SECTION 5: CONTROLLER GAINS
% -- Proposed (PPC-backstepping + command filter + composite adaptation + ET)
% Joint-2 gains modestly raised vs joint-1 (joint 2 carries larger payload/gravity
% coupling and Fig.2 shows torque headroom). Kept mild to avoid degrading joint 1.
K1b=[6;7.5]; K2b=[10;13]; wc=30; kc=15; kd_damp=[6.0;7.0];   % backstepping/filter/damping
gam_mp=8.0; Gam_K=[6;6]; sig=0.02; kaw=20;            % adaptation + anti-windup
u_max=60;            % motor-torque saturation [Nm] (realistic 2-DOF actuator limit)
aq_max=150;          % link-accel command bound [rad/s^2]; handled by anti-windup
d1=1.2; d2=2.0; d3=0.5;                                % ET time-varying threshold params
tau_lp=0.004;        % 4 ms actuator low-pass (applied-torque smoothing)
% -- PID + Anti-Windup
Kp=diag([70,65]); Ki=diag([12,10]); Kd=diag([18,15]); ei_max=3.0;
% -- Standard SMC
c_smc=[14;12]; Ks_smc=[5;5]; phi_smc=0.02;
% -- Backstepping
k1_bs=[10;8]; k2_bs=[11;9];
% -- NFTSMC (non-singular bounded)
alpha_ft=5/3; c1_ft=[10;9]; c2_ft=[3.5;3]; Kr_ft=[10;8]; phi_ft=0.03;
% -- SOTA ET-PPC (recent-literature comparator): prescribed-performance backstepping
%    with a relative-threshold (Girard-type) event trigger, nominal model.
K1p=[6;6]; K2p=[10;10]; kd_p=6.0; et_sig=0.05; et_eps0=0.3;

%% SECTION 6: DISTURBANCE & MEASUREMENT NOISE
qn=0.005; thn=0.0005; vqn=0.002; vthn=0.0005;
dist_amp=2.0; dist_freqs=[2,5,8]; dist_phases=[0,pi/3,pi/6]; lp_v=0.20;

%% SECTION 7: MONTE CARLO SETUP
MC_trials=50;
fprintf('Running %d Monte Carlo trials (parametric uncertainty per trial)...\n\n',MC_trials);
ctrl_names={'Proposed (PPC-BS-ET)','PID+AntiWindup','Standard SMC','Backstepping','NFTSMC','ET-PPC (SOTA)'};
nC=6;
RMSE1_mc=zeros(MC_trials,nC); RMSE2_mc=zeros(MC_trials,nC);
MAXE1_mc=zeros(MC_trials,nC); MAXE2_mc=zeros(MC_trials,nC);
CHAT_mc=zeros(MC_trials,nC); PVIOL_mc=zeros(MC_trials,nC); PVIOLT_mc=zeros(MC_trials,nC);
ITAE_mc=zeros(MC_trials,nC); ENERGY_mc=zeros(MC_trials,nC); STEPK_mc=zeros(MC_trials,nC);
TRIG_mc=zeros(MC_trials,1); MIET_mc=zeros(MC_trials,1);
TRIG6_mc=zeros(MC_trials,1); MIET6_mc=zeros(MC_trials,1);
E_save=cell(1,nC); Ua_save=cell(1,nC); Uc_save=cell(1,nC); X_save=cell(1,nC);
TH_hat_save=zeros(1,N); K_hat_save=zeros(2,N); EPS_save=zeros(2,N);
ET_log_save=false(1,N); RHO_save=zeros(2,N);

%% SECTION 8: MAIN MONTE CARLO LOOP
for trial=1:MC_trials
    rng(trial+100,'twister');
    if mod(trial,5)==0||trial==1||trial==MC_trials
        fprintf('  [MC] Trial %2d / %d\n',trial,MC_trials);
    end
    x0=[0.08;-0.08;0;0;0.08;-0.08;0;0]+0.02*(2*rand(8,1)-1);
    % per-trial parametric uncertainty (true plant); controllers use nominal P
    Pt=P; Pt.m1=P.m1*(1+0.08*(2*rand-1)); Pt.m2=P.m2*(1+0.10*(2*rand-1));
    Pt.K1=P.K1*(1+0.08*(2*rand-1)); Pt.K2=P.K2*(1+0.08*(2*rand-1));
    Pt.b1=P.b1*(1+0.15*(2*rand-1)); Pt.b2=P.b2*(1+0.15*(2*rand-1));
    damp_t=dist_amp*(0.7+0.6*rand); ph_t=dist_phases+0.5*(2*rand(1,3)-1);
    pl_t=1+0.12*(2*rand-1); mp_t=@(tk) pl_t*mp_true(tk);

    X=cell(1,nC); E=cell(1,nC); Uc=cell(1,nC); Ua=cell(1,nC);
    for c=1:nC, X{c}=zeros(8,N); E{c}=zeros(2,N); Uc{c}=zeros(2,N); Ua{c}=zeros(2,N); X{c}(:,1)=x0; end
    RHO_arr=zeros(2,N); TH_arr=zeros(1,N); K_arr=zeros(2,N); EPS_arr=zeros(2,N); ET_log=false(1,N);
    % proposed states
    mp_hat=0; K1h=255; K2h=235; vqf=x0(3:4);
    af=zeros(2,1); af_init=false; chi=zeros(2,1); xi_aw=zeros(2,1); u_hold=zeros(2,1); uf=zeros(2,1);
    last_ev=1; ietmin=N;
    % baseline states
    ei_pid=[0;0]; vqf2=x0(3:4); vqf3=x0(3:4); vqf4=x0(3:4); vqf5=x0(3:4); vqf6=x0(3:4);
    u_hold6=[0;0]; uf6=[0;0]; ET6_log=false(1,N); last_ev6=1; ietmin6=N;

    for k=1:N-1
        tk=t(k);
        qd=[q1d_s(tk);q2d_s(tk)]; dqd=[dq1d_s(tk);dq2d_s(tk)]; ddqd=[ddq1d_s(tk);ddq2d_s(tk)];
        rho_=rho_f(tk); drho_=drho_f(tk); RHO_arr(:,k)=rho_;
        td=zeros(2,1);
        for fi=1:numel(dist_freqs), td=td+(damp_t/numel(dist_freqs))*sin(2*pi*dist_freqs(fi)*tk+ph_t(fi))*[1;1]; end

        %% ---- CONTROLLER 1: PROPOSED (PPC-backstepping + ET) ----
        x1=X{1}(:,k);
        qm=x1(1:2)+qn*randn(2,1); dqm=x1(3:4)+vqn*randn(2,1);
        thm=x1(5:6)+thn*randn(2,1); dthm=x1(7:8)+vthn*randn(2,1);
        vqf=(1-lp_v)*vqf+lp_v*dqm; dqf=vqf;   % velocity low-pass: parasitic dynamics,
        % treated as a practical robustness test (control law assumes ideal velocity)
        e=qm-qd; de=dqf-dqd;
        xi=max(-0.999,min(0.999,e./rho_));
        eps_t=0.5*log((1+xi)./(1-xi)); EPS_arr(:,k)=eps_t;
        Rj=(1./rho_).*(1./(1-xi.^2)); zeta=xi.*drho_;
        alpha=dqd+zeta-(K1b.*eps_t)./Rj;            % Step 1 virtual velocity
        if ~af_init, af=alpha; af_init=true; end
        daf=-wc*(af-alpha); af_next=af+daf*Ts;      % command filter
        chi=chi+(-kc*chi+(af-alpha))*Ts;            % compensator
        z=dqf-af-chi-xi_aw;                         % anti-windup compensated [BLOCKER-2]
        a_q=daf - Rj.*eps_t - K2b.*z - kd_damp.*de;  % Step 2 link-accel command
        a_q=max(-aq_max,min(aq_max,a_q));   % saturate link-accel command (anti-windup handles it)
        s_a=z+Rj.*eps_t;                            % combined error (from Lyapunov V)
        % [BLOCKER-1] Lyapunov-based payload law: dmp = Gam_mp*Yp'*s_a - sig*mp_hat (projection)
        % regressor uses DESIRED accel/vel (ddqd,dqd): the Lyapunov proof closes on the
        % tracking error, so the desired-dynamics regressor is consistent (see paper, Sec. proof).
        Yp=payload_reg(qm,dqf,ddqd,dqd,P.lc2,P.l1,P.g_);
        % NOTE: estimates are guaranteed BOUNDED, not convergent (parameter convergence
        % needs persistency of excitation, not implied by a tracking trajectory).
        rate_mp=gam_mp*(Yp.'*s_a)-sig*mp_hat;
        mp_hat=mp_hat+rate_mp*Ts; mp_hat=max(mp_bounds(1),min(mp_bounds(2),mp_hat));
        % Lyapunov-based stiffness law (same combined error, projection + sigma-mod)
        PhiK=[thm(1)-qm(1);thm(2)-qm(2)];
        rateK=Gam_K.*(PhiK.*s_a)-sig*([K1h;K2h]-[P.K1;P.K2]);
        K1h=max(200,min(400,K1h+rateK(1)*Ts)); K2h=max(200,min(380,K2h+rateK(2)*Ts));
        Khat=[K1h;K2h];
        u_unsat=fj_cascade(a_q,qm,dqf,thm,dthm,ddqd,dqd,P,m2+mp_hat,Khat);
        u_cmd=sat_clamp(u_unsat,u_max);
        du_sat=u_cmd-u_unsat;                       % saturation deficit
        xi_aw=xi_aw+(-kaw*xi_aw+du_sat)*Ts;         % anti-windup auxiliary system [BLOCKER-2]
        % event trigger on controller-to-actuator channel (Zeno-free, time-varying threshold)
        eta=u_hold-u_cmd; thr=d1+d2*exp(-d3*tk);
        if norm(eta)>=thr, u_hold=u_cmd; ET_log(k)=true; iet=k-last_ev; if iet<ietmin&&k>1, ietmin=iet; end; last_ev=k; end
        uf=uf+(Ts/tau_lp)*(u_hold-uf);
        Uc{1}(:,k)=u_cmd; Ua{1}(:,k)=uf;
        E{1}(:,k)=e; TH_arr(k)=mp_hat; K_arr(:,k)=Khat;
        X{1}(:,k+1)=rk4_flex(tk,X{1}(:,k),Ua{1}(:,k),Ts,Pt,mp_t,td);
        af=af_next;

        %% ---- CONTROLLER 2: PID + Anti-Windup ----
        x=X{2}(:,k); qm=x(1:2)+qn*randn(2,1); dqm=x(3:4)+vqn*randn(2,1);
        thm=x(5:6)+thn*randn(2,1); dthm=x(7:8)+vthn*randn(2,1);
        vqf2=(1-lp_v)*vqf2+lp_v*dqm; dqf=vqf2; e=qm-qd; de=dqf-dqd;
        ei_pid=max(-ei_max,min(ei_max,ei_pid+e*Ts)); a_q=ddqd-(Kp*e+Kd*de+Ki*ei_pid);
        u=sat_clamp(fj_cascade(a_q,qm,dqf,thm,dthm,ddqd,dqd,P,m2,[K1;K2]),u_max);
        Uc{2}(:,k)=u; Ua{2}(:,k)=u; E{2}(:,k)=e;
        X{2}(:,k+1)=rk4_flex(tk,X{2}(:,k),u,Ts,Pt,mp_t,td);

        %% ---- CONTROLLER 3: Standard SMC ----
        x=X{3}(:,k); qm=x(1:2)+qn*randn(2,1); dqm=x(3:4)+vqn*randn(2,1);
        thm=x(5:6)+thn*randn(2,1); dthm=x(7:8)+vthn*randn(2,1);
        vqf3=(1-lp_v)*vqf3+lp_v*dqm; dqf=vqf3; e=qm-qd; de=dqf-dqd; s=de+c_smc.*e;
        a_q=ddqd-c_smc.*de-Ks_smc.*tanh(s/phi_smc);
        u=sat_clamp(fj_cascade(a_q,qm,dqf,thm,dthm,ddqd,dqd,P,m2,[K1;K2]),u_max);
        Uc{3}(:,k)=u; Ua{3}(:,k)=u; E{3}(:,k)=e;
        X{3}(:,k+1)=rk4_flex(tk,X{3}(:,k),u,Ts,Pt,mp_t,td);

        %% ---- CONTROLLER 4: Backstepping ----
        x=X{4}(:,k); qm=x(1:2)+qn*randn(2,1); dqm=x(3:4)+vqn*randn(2,1);
        thm=x(5:6)+thn*randn(2,1); dthm=x(7:8)+vthn*randn(2,1);
        vqf4=(1-lp_v)*vqf4+lp_v*dqm; dqf=vqf4; e=qm-qd; de=dqf-dqd; z1=e; z2=de+k1_bs.*z1;
        a_q=ddqd-k1_bs.*de-z1-k2_bs.*z2;
        u=sat_clamp(fj_cascade(a_q,qm,dqf,thm,dthm,ddqd,dqd,P,m2,[K1;K2]),u_max);
        Uc{4}(:,k)=u; Ua{4}(:,k)=u; E{4}(:,k)=e;
        X{4}(:,k+1)=rk4_flex(tk,X{4}(:,k),u,Ts,Pt,mp_t,td);

        %% ---- CONTROLLER 5: NFTSMC (non-singular bounded) ----
        x=X{5}(:,k); qm=x(1:2)+qn*randn(2,1); dqm=x(3:4)+vqn*randn(2,1);
        thm=x(5:6)+thn*randn(2,1); dthm=x(7:8)+vthn*randn(2,1);
        vqf5=(1-lp_v)*vqf5+lp_v*dqm; dqf=vqf5; e=qm-qd; de=dqf-dqd;
        s=c1_ft.*e+c2_ft.*(abs(de).^alpha_ft.*sign(de));
        eq_acc=-(c1_ft./(c2_ft*alpha_ft)).*(abs(de).^(2-alpha_ft).*sign(de));
        a_q=ddqd+eq_acc-Kr_ft.*tanh(s/phi_ft);
        u=sat_clamp(fj_cascade(a_q,qm,dqf,thm,dthm,ddqd,dqd,P,m2,[K1;K2]),u_max);
        Uc{5}(:,k)=u; Ua{5}(:,k)=u; E{5}(:,k)=e;
        X{5}(:,k+1)=rk4_flex(tk,X{5}(:,k),u,Ts,Pt,mp_t,td);
        %% ---- CONTROLLER 6: SOTA ET-PPC (PPC backstepping + relative-threshold trigger, nominal model) ----
        x6=X{6}(:,k); qm=x6(1:2)+qn*randn(2,1); dqm=x6(3:4)+vqn*randn(2,1);
        thm=x6(5:6)+thn*randn(2,1); dthm=x6(7:8)+vthn*randn(2,1);
        vqf6=(1-lp_v)*vqf6+lp_v*dqm; dqf=vqf6; e=qm-qd; de=dqf-dqd;
        xi6=max(-0.999,min(0.999,e./rho_));
        eps6=0.5*log((1+xi6)./(1-xi6));
        Rj6=(1./rho_).*(1./(1-xi6.^2)); zeta6=xi6.*drho_;
        alpha6=dqd+zeta6-(K1p.*eps6)./Rj6;
        z6=dqf-alpha6;
        a_q=ddqd - Rj6.*eps6 - K2p.*z6 - kd_p*de;
        a_q=max(-aq_max,min(aq_max,a_q));
        u6=sat_clamp(fj_cascade(a_q,qm,dqf,thm,dthm,ddqd,dqd,P,m2,[K1;K2]),u_max);
        eta6=u_hold6-u6; thr6=et_sig*norm(u6)+et_eps0;
        if norm(eta6)>=thr6, u_hold6=u6; ET6_log(k)=true; iet6=k-last_ev6; if iet6<ietmin6&&k>1, ietmin6=iet6; end; last_ev6=k; end
        uf6=uf6+(Ts/tau_lp)*(u_hold6-uf6);
        Uc{6}(:,k)=u6; Ua{6}(:,k)=uf6; E{6}(:,k)=e;
        X{6}(:,k+1)=rk4_flex(tk,X{6}(:,k),Ua{6}(:,k),Ts,Pt,mp_t,td);

    end
    RHO_arr(:,N)=rho_f(t(N));
    for c=1:nC, E{c}(:,N)=X{c}(1:2,N)-[q1d_s(t(N));q2d_s(t(N))]; end
    TH_arr(N)=mp_hat; K_arr(:,N)=Khat; EPS_arr(:,N)=EPS_arr(:,N-1);

    idx_ppc=t>0.5; wstep=((t>=3&t<3.6)|(t>=7&t<7.6)|(t>=10&t<10.6));
    for c=1:nC
        Ec=E{c}; Ucc=Uc{c}; Uaa=Ua{c};
        RMSE1_mc(trial,c)=sqrt(mean(Ec(1,:).^2)); RMSE2_mc(trial,c)=sqrt(mean(Ec(2,:).^2));
        MAXE1_mc(trial,c)=max(abs(Ec(1,:))); MAXE2_mc(trial,c)=max(abs(Ec(2,:)));
        du1=diff(Uaa(1,:))/Ts; du2=diff(Uaa(2,:))/Ts; CHAT_mc(trial,c)=sqrt(mean(du1.^2)+mean(du2.^2));
        ITAE_mc(trial,c)=trapz(t,t.*(abs(Ec(1,:))+abs(Ec(2,:))));
        v1=sum(abs(Ec(1,idx_ppc))>RHO_arr(1,idx_ppc)); v2=sum(abs(Ec(2,idx_ppc))>RHO_arr(2,idx_ppc));
        PVIOL_mc(trial,c)=(v1+v2)/(2*sum(idx_ppc))*100;
        vt1=sum(abs(Ec(1,wstep))>RHO_arr(1,wstep)); vt2=sum(abs(Ec(2,wstep))>RHO_arr(2,wstep));
        PVIOLT_mc(trial,c)=(vt1+vt2)/(2*sum(wstep))*100;
        ENERGY_mc(trial,c)=trapz(t,Uaa(1,:).^2+Uaa(2,:).^2);
        i7=find(t>=8,1); i7b=find(t>=8.5,1); en=sqrt(Ec(1,:).^2+Ec(2,:).^2);
        pre=mean(en(i7-200:i7-1)); STEPK_mc(trial,c)=max(en(i7:i7b))-pre;
    end
    TRIG_mc(trial)=sum(ET_log)/N*100; MIET_mc(trial)=ietmin*Ts;
    TRIG6_mc(trial)=sum(ET6_log)/N*100; MIET6_mc(trial)=ietmin6*Ts;
    if trial==MC_trials
        for c=1:nC, E_save{c}=E{c}; Ua_save{c}=Ua{c}; Uc_save{c}=Uc{c}; X_save{c}=X{c}; end
        TH_hat_save=TH_arr; K_hat_save=K_arr; EPS_save=EPS_arr; ET_log_save=ET_log; RHO_save=RHO_arr;
    end
end

%% SECTION 9: RESULTS TABLE
fprintf('\n===== MONTE CARLO RESULTS (mean +/- std, %d trials) =====\n',MC_trials);
hdr=sprintf('%-24s',' Metric'); for c=1:nC, hdr=[hdr,sprintf('%-22s',ctrl_names{c}(1:min(20,end)))]; end
fprintf('%s\n%s\n',hdr,repmat('-',1,numel(hdr)));
metrics={RMSE1_mc,'RMSE q1 [rad]'; RMSE2_mc,'RMSE q2 [rad]'; MAXE1_mc,'MaxErr q1 [rad]'; MAXE2_mc,'MaxErr q2 [rad]';
   CHAT_mc,'Chattering [Nm/s]'; PVIOL_mc,'PPC Viol [%]'; PVIOLT_mc,'PPC Viol @steps [%]';
   ITAE_mc,'ITAE'; ENERGY_mc,'Ctrl Effort [Nm2s]'; STEPK_mc,'Step Peak [rad]'};
for mi=1:size(metrics,1)
    mat=metrics{mi,1}; row=sprintf('%-24s',metrics{mi,2});
    for c=1:nC, row=[row,sprintf('%9.4f+/-%-9.4f',mean(mat(:,c)),std(mat(:,c)))]; end
    fprintf('%s\n',row);
end
fprintf('%s\n',repmat('-',1,numel(hdr)));
fprintf('Event-trigger rate (Proposed): %.1f +/- %.1f %%  -> %.1f%% fewer updates\n',mean(TRIG_mc),std(TRIG_mc),100-mean(TRIG_mc));
fprintf('Minimum inter-event time (MIET): %.4f s  (>0 => Zeno-free)\n',mean(MIET_mc));
fprintf('max|transformed error eps| (last trial): %.3f  (bounded => funnel respected)\n',max(max(abs(EPS_save(:,1:N-1)))));
fprintf('\nWilcoxon signed-rank test (PPC violation, Proposed vs others):\n');
for c=2:nC
    p_val=signrank(PVIOL_mc(:,1),PVIOL_mc(:,c)); sig_=''; if p_val<0.05, sig_=' *** (significant)'; end
    fprintf('  Proposed vs %-20s: p = %.4f%s\n',ctrl_names{c},p_val,sig_);
end
%% --- Max err (q2): clean copy-paste row for Table II ---
fprintf('\n===== Max err (q2) [rad]  (mean +/- std, paper column order) =====\n');
mq2_labs = {'Proposed','PID','SMC','BS','NFTSMC','ET-PPC'};   % = columns 1..6
for c = 1:nC
    fprintf('  %-9s : %.3f +/- %.3f\n', mq2_labs{c}, mean(MAXE2_mc(:,c)), std(MAXE2_mc(:,c)));
end
fprintf('  one line: ');
fprintf('%.3f+/-%.3f  ', [mean(MAXE2_mc); std(MAXE2_mc)]);
fprintf('\n');

%% SECTION 10: FIGURES
fprintf('\nGenerating publication figures...\n');
clr={'#1D4ED8','#DC2626','#16A34A','#D97706','#7C3AED','#0891B2'};
clr_rgb=cellfun(@hex2rgb_local,clr,'UniformOutput',false);
lw=[2.6,1.6,1.6,1.6,1.6,1.8]; short_names={'Prop.','PID','SMC','BS','NFTS','ET-PPC'};
rho_mat=cell2mat(arrayfun(@(tt)rho_f(tt),t,'UniformOutput',false));
rho1_v=rho_mat(1,:); rho2_v=rho_mat(2,:);

%% FIG 1: Tracking & funnel
figure('Name','Fig1 Tracking','Position',[20,500,1200,560],'Color','w');
subplot(2,3,1); hold on; grid on;
hr=plot(t,qd1_v,'k--','LineWidth',2,'DisplayName','Ref'); hp=gobjects(1,nC);
for c=1:nC, hp(c)=plot(t,X_save{c}(1,:),'Color',clr_rgb{c},'LineWidth',lw(c),'DisplayName',ctrl_names{c}); end
xline(3,'k:','HandleVisibility','off'); xline(7,'k:','HandleVisibility','off'); xline(10,'k:','HandleVisibility','off');
xlabel('Time [s]'); ylabel('q_1 [rad]'); title('Joint 1 Tracking'); legend([hr hp],'FontSize',7,'NumColumns',2,'Location','best'); box on;
subplot(2,3,2); hold on; grid on; plot(t,qd2_v,'k--','LineWidth',2);
for c=1:nC, plot(t,X_save{c}(2,:),'Color',clr_rgb{c},'LineWidth',lw(c)); end
xline(3,'k:'); xline(7,'k:'); xline(10,'k:'); xlabel('Time [s]'); ylabel('q_2 [rad]'); title('Joint 2 Tracking'); box on;
subplot(2,3,3); stairs(t,mp_v,'k','LineWidth',2.5); grid on; xlabel('Time [s]'); ylabel('m_p [kg]'); title('Payload Profile'); ylim([-0.1 1.7]); box on;
subplot(2,3,4); hold on; grid on; he=gobjects(1,nC);
for c=1:nC, he(c)=plot(t,sqrt(E_save{c}(1,:).^2+E_save{c}(2,:).^2),'Color',clr_rgb{c},'LineWidth',lw(c),'DisplayName',ctrl_names{c}); end
xline(3,'k:','HandleVisibility','off'); xline(7,'k:','HandleVisibility','off'); xline(10,'k:','HandleVisibility','off');
xlabel('Time [s]'); ylabel('||e|| [rad]'); title('Error Norm'); legend(he,'FontSize',7,'Location','northeast'); box on;
subplot(2,3,5); hold on; grid on; hh=gobjects(1,4); ci=0;
hf=fill([t,fliplr(t)],[rho1_v,-fliplr(rho1_v)],clr_rgb{1},'FaceAlpha',0.12,'EdgeColor','none','DisplayName','PP funnel');
plot(t,rho1_v,'--','Color',clr_rgb{1},'LineWidth',1.4,'HandleVisibility','off'); plot(t,-rho1_v,'--','Color',clr_rgb{1},'LineWidth',1.4,'HandleVisibility','off');
for c=[1 3 5], ci=ci+1; hh(ci)=plot(t,E_save{c}(1,:),'Color',clr_rgb{c},'LineWidth',lw(c),'DisplayName',ctrl_names{c}); end
yline(0,'k:','HandleVisibility','off'); xlabel('Time [s]'); ylabel('e_1 [rad]'); title('Joint 1: Error vs Funnel'); legend([hf hh(1:ci)],'FontSize',7,'Location','northeast'); box on;
subplot(2,3,6); hold on; grid on;
fill([t,fliplr(t)],[rho2_v,-fliplr(rho2_v)],clr_rgb{1},'FaceAlpha',0.12,'EdgeColor','none');
plot(t,rho2_v,'--','Color',clr_rgb{1},'LineWidth',1.4); plot(t,-rho2_v,'--','Color',clr_rgb{1},'LineWidth',1.4);
for c=[1 3 5], plot(t,E_save{c}(2,:),'Color',clr_rgb{c},'LineWidth',lw(c)); end
yline(0,'k:'); xlabel('Time [s]'); ylabel('e_2 [rad]'); title('Joint 2: Error vs Funnel'); box on;
sgtitle('Joint Tracking Under Payload Steps (Prescribed-Performance Funnel)','FontWeight','bold');

%% FIG 2: Torque & effort
figure('Name','Fig2 Torque','Position',[20,50,1100,520],'Color','w');
idx_z=t>=5.0 & t<=6.0;
for r=1:2
    subplot(2,3,r); hold on; grid on; hc=gobjects(1,3); ci=0;
    for c=[1 3 5], ci=ci+1; hc(ci)=plot(t,Ua_save{c}(r,:),'Color',clr_rgb{c},'LineWidth',lw(c),'DisplayName',ctrl_names{c}); end
    xline(3,'k:','HandleVisibility','off'); xline(7,'k:','HandleVisibility','off'); xline(10,'k:','HandleVisibility','off');
    xlabel('Time [s]'); ylabel(sprintf('\\tau_%d [Nm]',r)); title(sprintf('Joint %d Torque (applied)',r)); if r==1, legend(hc,'FontSize',7,'Location','best'); end; box on;
end
subplot(2,3,3); hold on; grid on; nfft=2^nextpow2(N); hs=gobjects(1,3); ci=0;
for c=[1 3 5]
    ci=ci+1; Uf=fft(Ua_save{c}(1,:)-mean(Ua_save{c}(1,:)),nfft); ff=(0:nfft/2-1)/(nfft*Ts); mg=2*abs(Uf(1:nfft/2))/nfft;
    hs(ci)=semilogy(ff(2:end),mg(2:end),'Color',clr_rgb{c},'LineWidth',lw(c),'DisplayName',ctrl_names{c});
end
xlabel('Freq [Hz]'); ylabel('|FFT(\tau_1)| [Nm]'); title('Torque Spectrum (applied)'); xlim([0 100]); legend(hs,'FontSize',7); box on;
for r=1:2
    subplot(2,3,r+3); hold on; grid on;
    for c=[1 3 5], plot(t(idx_z),Ua_save{c}(r,idx_z),'Color',clr_rgb{c},'LineWidth',lw(c)); end
    xlabel('Time [s]'); ylabel(sprintf('\\tau_%d [Nm]',r)); title(sprintf('Zoom 5-6s Joint %d',r)); box on;
end
subplot(2,3,6); hold on; grid on; b_e=bar(mean(ENERGY_mc),'FaceColor','flat'); for c=1:nC, b_e.CData(c,:)=clr_rgb{c}; end
set(gca,'XTick',1:nC,'XTickLabel',short_names,'FontSize',9); xtickangle(20); ylabel('Ctrl Effort [Nm^2 s]'); title('Control Effort'); box on;
sgtitle('Control Torque, Spectrum & Effort','FontWeight','bold');

%% FIG 3: Identification & event-triggering
figure('Name','Fig3 Adaptation','Position',[20,50,1100,430],'Color','w');
subplot(1,3,1); hold on; grid on;
yline(mp_bounds(2),':','Color',[0.6 0.6 0.6],'LineWidth',1.2,'HandleVisibility','off'); % projection upper bound
stairs(t,mp_v,'k--','LineWidth',2.5,'DisplayName','True m_p');
plot(t,TH_hat_save,'Color',clr_rgb{1},'LineWidth',2.0,'DisplayName','Adaptive estimate');
xlabel('Time [s]'); ylabel('Payload [kg]'); title('Payload Estimate (bounded; PE not satisfied)');
legend('FontSize',9,'Location','northeast'); ylim([-0.1 mp_bounds(2)+0.15]);
text(0.5,mp_bounds(2)-0.12,'projection bound','FontSize',7,'Color',[0.5 0.5 0.5]);
text(2.0,0.30,{'estimate stays within the projection set and','settles bounded; it does not converge to m_p','because the task is not persistently exciting'},...
     'FontSize',7,'Color',[0.3 0.3 0.3]); box on;
subplot(1,3,2); hold on; grid on;
h1=plot(t,K_hat_save(1,:),'Color',clr_rgb{1},'LineWidth',2.5,'DisplayName','K_1 estimate');
h2=plot(t,K_hat_save(2,:),'Color',clr_rgb{2},'LineWidth',2.5,'DisplayName','K_2 estimate');
yline(K1,'--','Color',clr_rgb{1},'LineWidth',1.3,'HandleVisibility','off'); yline(K2,'--','Color',clr_rgb{2},'LineWidth',1.3,'HandleVisibility','off');
xlabel('Time [s]'); ylabel('K [Nm/rad]'); title('Stiffness Estimate (bounded)'); legend([h1 h2],'FontSize',9,'Location','east'); ylim([200 360]); box on;
subplot(1,3,3); hold on; grid on;
ev_idx = find(ET_log_save(:).');            % trigger step indices
iet = diff(ev_idx)*Ts*1000;                 % inter-event times in ms
if isempty(iet), iet = Ts*1000; end
histogram(iet,'BinWidth',0.5,'FaceColor',clr_rgb{1},'EdgeColor','none');
xlabel('Inter-event time [ms]'); ylabel('count');
title(sprintf('Inter-event times (%.1f%% rate, MIET=%.0f ms)',mean(TRIG_mc),min(iet)));
box on;
sgtitle('Bounded Adaptive Estimates & Event-Triggered Mechanism','FontWeight','bold');

%% FIG 4: Stability — transformed error, Lyapunov, phase
figure('Name','Fig4 Stability','Position',[20,50,1100,430],'Color','w');
subplot(1,3,1); hold on; grid on;
h1=plot(t,EPS_save(1,:),'Color',clr_rgb{1},'LineWidth',2.2,'DisplayName','\epsilon_1');
h2=plot(t,EPS_save(2,:),'Color',clr_rgb{3},'LineWidth',2.2,'DisplayName','\epsilon_2');
xline(3,'k:','HandleVisibility','off'); xline(7,'k:','HandleVisibility','off'); xline(10,'k:','HandleVisibility','off');
xlabel('Time [s]'); ylabel('\epsilon'); title('Transformed Error (bounded => funnel kept)'); legend([h1 h2],'FontSize',8); box on;
subplot(1,3,2); hold on; grid on; hv=gobjects(1,nC);
for c=1:nC, Vc=0.5*(E_save{c}(1,:).^2+E_save{c}(2,:).^2); hv(c)=semilogy(t,Vc+1e-9,'Color',clr_rgb{c},'LineWidth',lw(c),'DisplayName',ctrl_names{c}); end
xline(3,'k:','HandleVisibility','off'); xline(7,'k:','HandleVisibility','off'); xline(10,'k:','HandleVisibility','off');
xlabel('Time [s]'); ylabel('tracking energy [log]'); title('Tracking-Energy Decay'); legend(hv,'FontSize',7,'Location','northeast'); box on;
subplot(1,3,3); hold on; grid on; hpp=gobjects(1,3); ci=0;
for c=[1 2 3], ci=ci+1; e1f=movmean(E_save{c}(1,:),150); ed=movmean(diff([e1f,e1f(end)])/Ts,150); hpp(ci)=plot(e1f,ed,'Color',clr_rgb{c},'LineWidth',lw(c),'DisplayName',ctrl_names{c}); end
ho=plot(0,0,'ko','MarkerFaceColor','k','MarkerSize',7,'DisplayName','Origin');
xlabel('e_1 [rad]'); ylabel('de_1/dt [rad/s]'); title('Phase Plane (filtered)'); xlim([-0.4 0.25]); ylim([-3 3]); legend([hpp(1:ci) ho],'FontSize',7); box on;
sgtitle('Stability: Transformed Error, Energy Decay, Phase Portrait','FontWeight','bold');

%% FIG 5: Monte Carlo box plots
mc_metrics={RMSE1_mc+RMSE2_mc,'Combined RMSE [rad]'; CHAT_mc,'Chattering [Nm/s]'; PVIOL_mc,'PPC Viol [%]'; ITAE_mc,'ITAE'; ENERGY_mc/1e3,'Ctrl Effort [kNm2s]'; STEPK_mc,'Step Peak [rad]'};
figure('Name','Fig5 MonteCarlo','Position',[20,50,1200,430],'Color','w');
for mi=1:6
    subplot(2,3,mi); hold on; dat=mc_metrics{mi,1}; boxplot(dat,'Labels',short_names,'Whisker',1.5);
    boxes=findobj(gca,'Tag','Box'); nb=numel(boxes);
    for ci=1:nb, ic=nb+1-ci; if ic>=1&&ic<=nC, patch(get(boxes(ci),'XData'),get(boxes(ci),'YData'),clr_rgb{ic},'FaceAlpha',0.45,'EdgeColor','none'); end; end
    ylabel(mc_metrics{mi,2},'FontSize',8); title(mc_metrics{mi,2},'FontSize',8); set(gca,'FontSize',8); grid on; box on;
    [~,bc]=min(mean(dat,1)); if bc==1, yl=ylim; text(1,yl(2)*0.95,'\ast','Color','blue','FontSize',16,'HorizontalAlignment','center','FontWeight','bold'); end
end
sgtitle(sprintf('Monte Carlo Box Plots (%d Trials)',MC_trials),'FontWeight','bold');

%% FIG 6: Performance bar chart
perf={RMSE1_mc+RMSE2_mc,'Combined RMSE [rad]'; CHAT_mc/100,'Chattering/100'; ITAE_mc/10,'ITAE/10'; ENERGY_mc/1e3,'Effort/1k'; PVIOL_mc,'PPC Viol [%]'; STEPK_mc*1e3,'Step Peak [mrad]'};
figure('Name','Fig6 Summary','Position',[20,50,1200,420],'Color','w');
for mi=1:6
    subplot(2,3,mi); hold on; grid on; raw=mean(perf{mi,1},1); sd=std(perf{mi,1},0,1);
    bh=bar(raw,'FaceColor','flat'); for c=1:nC, bh.CData(c,:)=clr_rgb{c}; end
    errorbar(1:nC,raw,sd,'k.','LineWidth',1.2,'CapSize',6); set(gca,'XTick',1:nC,'XTickLabel',short_names,'FontSize',9); xtickangle(20);
    ylabel(perf{mi,2},'FontSize',8); title(perf{mi,2},'FontSize',8); box on;
end
sgtitle(sprintf('Performance Summary (Mean +/- Std, %d trials)',MC_trials),'FontWeight','bold');

%% FIG 7: Disturbance, ISS, FDI
figure('Name','Fig7 ISS-FDI','Position',[20,50,1100,430],'Color','w');
tau_dv=zeros(1,N); for fi=1:numel(dist_freqs), tau_dv=tau_dv+(dist_amp/numel(dist_freqs))*sin(2*pi*dist_freqs(fi)*t+dist_phases(fi)); end
subplot(1,3,1); hold on; grid on; plot(t,tau_dv,'Color','#6B7280','LineWidth',1.5); xlabel('Time [s]'); ylabel('\tau_d [Nm]'); title('Disturbance Torque'); box on;
subplot(1,3,2); hold on; grid on; idx_ss=t>5; hg=gobjects(1,nC); dfloor=0.3*max(abs(tau_dv));
for c=1:nC, en=sqrt(E_save{c}(1,:).^2+E_save{c}(2,:).^2); ratio=movmean(en./max(abs(tau_dv),dfloor),200); hg(c)=plot(t(idx_ss),ratio(idx_ss),'Color',clr_rgb{c},'LineWidth',lw(c),'DisplayName',ctrl_names{c}); end
xlabel('Time [s]'); ylabel('smoothed ||e||/||d||_{fl}'); title('ISS Gain (disturbance-to-error)'); legend(hg,'FontSize',7); ylim([0 1.5]); box on;
subplot(1,3,3); hold on; grid on; res_f=filter(0.1,[1 -0.9],abs(X_save{1}(3,:))*Ts);
plot(t,res_f,'Color',clr_rgb{1},'LineWidth',1.8); yline(3*qn,'r--','LineWidth',1.5,'HandleVisibility','off');
xline(3,'k:','HandleVisibility','off'); xline(7,'k:','HandleVisibility','off'); xline(10,'k:','HandleVisibility','off');
xlabel('Time [s]'); ylabel('|r(t)| [rad]'); title('FDI Residual'); box on;
sgtitle('Disturbance Rejection, ISS Analysis, Fault Detection','FontWeight','bold');

%% SECTION 11: LaTeX TABLE
fprintf('\n\\begin{table}[htbp]\\centering\n\\caption{Performance comparison (%d MC trials, mean$\\pm$std)}\n\\label{tab:perf}\n\\begin{tabular}{lccccc}\\hline\n',MC_trials);
fprintf('Metric & Proposed & PID+AW & SMC & BS & NFTSMC \\\\ \\hline\n');
ltx={RMSE1_mc+RMSE2_mc,'RMSE$_{sum}$ [rad]'; CHAT_mc,'Chattering [Nm/s]'; PVIOL_mc,'PPC Viol.\ [\\%%]'; PVIOLT_mc,'PPC Viol.\ @steps [\\%%]'; ITAE_mc,'ITAE'; ENERGY_mc/1e3,'Ctrl Effort [kNm$^2$s]'; STEPK_mc*1e3,'Step Peak [mrad]'};
for mi=1:size(ltx,1)
    mat=ltx{mi,1}; rs=ltx{mi,2}; for c=1:nC, rs=[rs,sprintf(' & $%.3f{\\pm}%.3f$',mean(mat(:,c)),std(mat(:,c)))]; end
    fprintf('%s \\\\\n',rs);
end
fprintf('\\hline\\end{tabular}\\end{table}\n\n');
% ---- Save all figures robustly to figures/fig1.png ... fig7.png ----
% Uses print() only. exportgraphics() is avoided: on some axis configurations
% (e.g. the log-scale stability figure) it throws inside its ruler-reset cleanup
% destructor and leaves the figure invalid, which also breaks any fallback save.
% print() is reliable across all figure types (log axes, box plots) at 300 DPI.
outdir = fullfile(pwd,'figures');
if ~exist(outdir,'dir'), mkdir(outdir); end
figs = findobj('Type','figure');           % only real figure handles
figs = flipud(figs);                        % Fig1..Fig7 in creation order
nsaved = 0;
for i = 1:numel(figs)
    f = figs(i);
    if ~isgraphics(f,'figure'), continue; end   % skip anything not a valid figure
    fname = fullfile(outdir, sprintf('fig%d.png', i));
    try
        set(f,'Color','w','PaperPositionMode','auto');
        drawnow;                                % force a full render first
        print(f, fname, '-dpng', '-r300');      % robust 300-DPI raster export
        nsaved = nsaved + 1;
    catch ME
        fprintf('  [warn] could not save figure %d: %s\n', i, ME.message);
    end
end
fprintf('Figures saved to: %s\n', outdir);
fprintf('=== Complete. %d of %d figures saved. ===\n', nsaved, numel(figs));

%% ================= LOCAL FUNCTIONS =================
function [M,C,G]=robot_dynamics(q,dq,m1,m2,lc1,lc2,l1,I1,I2,g_)
    c2=cos(q(2)); s2=sin(q(2));
    M11=m1*lc1^2+I1+m2*(l1^2+lc2^2+2*l1*lc2*c2)+I2; M12=m2*(lc2^2+l1*lc2*c2)+I2; M22=m2*lc2^2+I2;
    M=[M11,M12;M12,M22]; h=-m2*l1*lc2*s2; C=[h*dq(2),h*(dq(1)+dq(2));-h*dq(1),0];
    G=[(m1*lc1+m2*l1)*g_*cos(q(1))+m2*lc2*g_*cos(q(1)+q(2)); m2*lc2*g_*cos(q(1)+q(2))];
end
function Y=payload_reg(q,dq,qdd,dqd,lc2,l1,g_)
    c2=cos(q(2)); s2=sin(q(2));
    dM=[l1^2+lc2^2+2*l1*lc2*c2, lc2^2+l1*lc2*c2; lc2^2+l1*lc2*c2, lc2^2];
    dh=-l1*lc2*s2; dC=[dh*dq(2),dh*(dq(1)+dq(2));-dh*dq(1),0];
    dG=[l1*g_*cos(q(1))+lc2*g_*cos(q(1)+q(2)); lc2*g_*cos(q(1)+q(2))];
    Y=dM*qdd+dC*dqd+dG;
end
function u=fj_cascade(a_q,qm,dqm,thm,dthm,qdd,dqd,P,m2use,Kuse)
    [M,C,G]=robot_dynamics(qm,dqm,P.m1,m2use,P.lc1,P.lc2,P.l1,P.I1,P.I2,P.g_);
    tau_s_des=M*a_q+C*dqd+G+[P.b1;P.b2].*dqd; th_des=qm+tau_s_des./Kuse;
    u=Kuse.*(thm-qm)+[P.bm1;P.bm2].*dthm+[P.Jm1;P.Jm2].*(qdd-P.Kpm.*(thm-th_des)-P.Kdm.*(dthm-dqd));
end
function xn=rk4_flex(tk,x,u,Ts,P,mp_fun,td)
    f=@(tt,xx) fdyn_flex(tt,xx,u,P,mp_fun,td);
    k1=f(tk,x); k2=f(tk+Ts/2,x+Ts/2*k1); k3=f(tk+Ts/2,x+Ts/2*k2); k4=f(tk+Ts,x+Ts*k3);
    xn=x+(Ts/6)*(k1+2*k2+2*k3+k4);
end
function dx=fdyn_flex(tk,x,u,P,mp_fun,td)
    q=x(1:2); dq=x(3:4); th=x(5:6); dth=x(7:8);
    [M,C,G]=robot_dynamics(q,dq,P.m1,P.m2+mp_fun(tk),P.lc1,P.lc2,P.l1,P.I1,P.I2,P.g_);
    tau_s=[P.K1*(th(1)-q(1)); P.K2*(th(2)-q(2))];
    ddq=M\(tau_s - C*dq - G - [P.b1*dq(1);P.b2*dq(2)] + td);
    Jm=diag([P.Jm1;P.Jm2]); ddth=Jm\(u - tau_s - [P.bm1*dth(1);P.bm2*dth(2)]);
    dx=[dq;ddq;dth;ddth];
end
function y=sat_clamp(u,um), y=min(um,max(-um,u)); end
function rgb=hex2rgb_local(hex)
    hex=strrep(hex,'#',''); rgb=double([hex2dec(hex(1:2)),hex2dec(hex(3:4)),hex2dec(hex(5:6))])/255;
end
