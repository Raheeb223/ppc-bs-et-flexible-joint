%==========================================================================
% FJ3_PPC.m  --  three-link study (protocol: results/three_link_protocol.md)
%
% Planar n-link flexible-joint arm (n = 3 here) with the proposed controller
% (two backstepping steps, adaptive payload and stiffnesses, event-triggered
% spring-torque set-point, drive servo, widening funnel) and the baselines
% PID+AW, BS and ET-PPC, all with the same drive servo, actuator lag and
% noise as in FJ_PPC_ETC_v2.m.
%
% Run with env STAGE = check | pred0 | tune | pred | mc | grid
%   check : n-link model against the two-link model of FJ_PPC_ETC_v2.m, and
%           the two-link prediction of the narrowest funnel (0.0509 rad)
%   pred0 : narrowest funnel with the base gains -> final width of the study
%   tune  : bandwidth factor of every controller (seeds 3001-3010)
%   pred  : narrowest funnel with the tuned gains (written before 'grid')
%   mc    : 50 Monte-Carlo trials (seeds 1-50)
%   grid  : fixed-funnel simulations around the prediction (seeds 5001-5010)
%==========================================================================
function FJ3_PPC()
here = fileparts(mfilename('fullpath')); if isempty(here), here = pwd; end
RESDIR = fullfile(here,'results'); F = fullfile(RESDIR,'three_link_state.mat');
st = getenv('STAGE'); S = setup3();
names = {'Proposed','PID+AW','','BS','','ET-PPC'}; CT = [1 2 4 6];
switch st
    case 'check'
        self_check(RESDIR);
    case 'pred0'
        rc = predicted_width_n(S, 1);
        rinf = max(0.08, ceil(1.4*rc/0.005 - 1e-9)*0.005);
        save(F, 'rc', 'rinf');
        fid = fopen(fullfile(RESDIR,'three_link_pred0.txt'),'w');
        o2(fid, 'Three-link arm, stage pred0 (%s)\n', datestr(now));
        o2(fid, 'predicted narrowest final width, base gains: %.4f rad\n', rc);
        o2(fid, 'final funnel width of the study, max(0.08, 1.4 rho*) rounded up to 5 mrad: %.3f rad\n', rinf);
        fclose(fid);
    case 'tune'
        X = load(F); S = set_funnel(S, X.rinf*ones(S.n,1));
        fac = 2.^(-1:0.25:1.5); NT = 10; nf = numel(fac);
        [cc, ff, tt] = ndgrid(1:numel(CT), 1:nf, 1:NT); cc = cc(:); ff = ff(:); tt = tt(:);
        V = zeros(numel(cc), 4);
        parfor q = 1:numel(cc)
            Sq = S; Sq.kappa(CT(cc(q))) = fac(ff(q));
            L = sim3(CT(cc(q)), Sq, make_trial3(Sq, 3000+tt(q)), struct());
            dv = ~all(isfinite(L.e(:))) || max(abs(L.e(:))) > 1;
            lf = dv || any(any(abs(L.e) >= Sq.RHO1));
            V(q,:) = [dv, lf, any(L.sat), rmse_n(L)];
        end
        kap = ones(1,6); TU = cell(numel(CT),1); rule = cell(numel(CT),1);
        for i = 1:numel(CT)
            R = zeros(nf, 4);
            for j = 1:nf
                m = V(cc==i & ff==j, :);
                R(j,:) = [any(m(:,1)), any(m(:,2)), any(m(:,3)), mean(m(:,4))];
            end
            ok = ~R(:,1) & ~R(:,2) & ~R(:,3); rule{i} = 'strict';
            if ~any(ok), ok = ~R(:,1) & ~R(:,2); rule{i} = 'saturation condition dropped'; end
            if any(ok)
                r = R(:,4); r(~ok) = Inf; [~, jb] = min(r); kap(CT(i)) = fac(jb);
            else
                rule{i} = 'no admissible factor, chi = 1';
            end
            TU{i} = R;
        end
        save(F, '-append', 'kap', 'TU', 'fac', 'rule');
        fid = fopen(fullfile(RESDIR,'three_link_tuning.txt'),'w');
        o2(fid, 'Three-link arm, gain tuning (seeds 3001-3010), final width %.3f rad\n', X.rinf);
        o2(fid, '%-10s', 'chi'); o2(fid, '%9.3f', fac); o2(fid, '\n');
        for i = 1:numel(CT)
            R = TU{i};
            o2(fid, '%-10s', names{CT(i)});
            for j = 1:nf
                if R(j,1) || R(j,2), o2(fid, '%9s', 'x');
                elseif R(j,3), o2(fid, '%8.1fs', 1e3*R(j,4));
                else, o2(fid, '%9.1f', 1e3*R(j,4)); end
            end
            o2(fid, '   chosen chi = %.3f (%s)\n', kap(CT(i)), rule{i});
        end
        o2(fid, 'entries: mean RMSE_sum [mrad]; x: a trial diverged or left the funnel; s: the actuator saturated\n');
        fclose(fid);
    case 'pred'
        X = load(F); S.kappa = X.kap;
        rc2 = predicted_width_n(S, 1);
        save(F, '-append', 'rc2');
        fid = fopen(fullfile(RESDIR,'three_link_pred.txt'),'w');
        o2(fid, 'Three-link arm, stage pred (%s), before the grid simulations\n', datestr(now));
        o2(fid, 'predicted narrowest final width, tuned gains (chi = %.3f): %.4f rad\n', X.kap(1), rc2);
        fclose(fid);
    case 'mc'
        X = load(F); S.kappa = X.kap; S = set_funnel(S, X.rinf*ones(S.n,1));
        MC = 50; nc = numel(CT); Q = zeros(MC, nc, 6);
        parfor tr = 1:MC
            TR = make_trial3(S, tr); row = zeros(nc, 6);
            for i = 1:nc
                L = sim3(CT(i), S, TR, struct());
                dv = ~all(isfinite(L.e(:))) || max(abs(L.e(:))) > 1;
                lf = dv || any(any(abs(L.e) >= S.RHO1));
                pk = max(max(abs(L.e)./S.RHO1)); if ~isfinite(pk), pk = Inf; end
                row(i,:) = [lf, dv, rmse_n(L), pk, 100*mean(L.sat), 100*mean(L.trig)];
            end
            Q(tr,:,:) = row;
        end
        save(fullfile(RESDIR,'three_link_mc.mat'), 'Q', 'CT', 'names', 'X');
        fid = fopen(fullfile(RESDIR,'three_link_mc.txt'),'w');
        o2(fid, 'Three-link arm, %d Monte-Carlo trials (seeds 1-%d), final width %.3f rad\n', MC, MC, X.rinf);
        o2(fid, '%-10s %6s %6s %8s %18s %18s %10s %10s %12s\n', '', 'chi', 'left', 'lost', 'RMSE_sum [mrad]', 'margin', 'sat. %', 'update %', 'Wilcoxon p');
        for i = 1:nc
            m = squeeze(Q(:,i,:)); ok = m(:,2) == 0; p = NaN;
            if i > 1
                a = squeeze(Q(:,1,:)); okp = ok & a(:,2) == 0;
                if nnz(okp) > 5, p = signrank(a(okp,3), m(okp,3)); end
            end
            o2(fid, '%-10s %6.3f %6d %8d %10.1f +- %5.1f %10.3f +- %5.3f %10.3f %10.1f %12.3g\n', names{CT(i)}, X.kap(CT(i)), ...
                sum(m(:,1)), sum(m(:,2)), 1e3*mean(m(ok,3)), 1e3*std(m(ok,3)), mean(m(ok,4)), std(m(ok,4)), ...
                mean(m(:,5)), mean(m(:,6)), p);
        end
        o2(fid, '(RMSE and margin over the trials that kept stability; Wilcoxon: paired, proposed against the controller)\n');
        fclose(fid);
    case {'grid', 'gridx'}
        X = load(F); S.kappa = X.kap;
        lo = max(0.005, round(0.5*X.rc2/0.005)*0.005); hi = round(2*X.rc2/0.005)*0.005;
        rg = lo:0.005:hi; NT = 10;
        if strcmp(st, 'gridx')               % exploratory extension, not in the protocol
            rg = hi+0.005:0.005:0.150;
        end
        [jj, tt] = ndgrid(1:numel(rg), 1:NT); jj = jj(:); tt = tt(:);
        V = zeros(numel(jj),1);
        parfor q = 1:numel(jj)
            Sq = set_funnel(S, rg(jj(q))*ones(S.n,1));
            L = sim3(1, Sq, make_trial3(Sq, 5000+tt(q)), struct('aw',0));
            V(q) = ~all(isfinite(L.e(:))) || any(any(abs(L.e) >= Sq.RHO1));
        end
        OUT = zeros(1, numel(rg)); for j = 1:numel(rg), OUT(j) = sum(V(jj==j)); end
        j = find(cumsum(OUT(end:-1:1)) > 0, 1);
        if isempty(j), W = rg(1); elseif j > 1, W = rg(end-j+2); else, W = NaN; end
        CA = all(OUT(rg < X.rc2) == NT); CB = all(OUT(rg >= 1.4*X.rc2 - 1e-12) == 0);
        save(fullfile(RESDIR,[st '_three_link.mat']), 'OUT', 'rg', 'NT', 'W', 'CA', 'CB', 'X');
        fid = fopen(fullfile(RESDIR,['three_link_' st '.txt']),'w');
        o2(fid, 'Three-link arm, narrowest funnel (stage %s): fixed funnel, seeds 5001-%d, prediction %.4f rad (tuned gains)\n', st, 5000+NT, X.rc2);
        if strcmp(st, 'gridx'), o2(fid, 'EXPLORATORY extension above the grid of the protocol, run after stage grid\n'); end
        o2(fid, '%-12s', 'rho_inf'); o2(fid, '%7.3f', rg); o2(fid, '\n%-12s', 'left (of 10)'); o2(fid, '%7d', OUT); o2(fid, '\n');
        o2(fid, 'observed interval (%.3f, %.3f], gap %.1f %%; (a) %d, (b) %d\n', W-0.005, W, 100*((W-0.005)/X.rc2-1), CA, CB);
        o2(fid, '(a): all trials leave the funnel at every width below rho*; (b): no trial leaves it at 1.4 rho* or wider\n');
        fclose(fid);
    case 'diag'                               % gap diagnostic (three_link_diag_protocol.md)
        X = load(F); runs = {'A: chi = 1.0', 1.0, 60; 'B: chi = 0.841', 2^-0.25, 60; 'C: chi = 0.595, no torque limit', X.kap(1), 1e9};
        nr = size(runs,1); PR = zeros(nr,1);
        for r = 1:nr
            Sr = S; Sr.kappa(1) = runs{r,2}; Sr.umax = runs{r,3};
            if r < 3, PR(r) = predicted_width_n(Sr, 1); else, PR(r) = X.rc2; end
        end
        fid = fopen(fullfile(RESDIR,'three_link_diag_pred.txt'),'w');
        o2(fid, 'Three-link gap diagnostic: predictions, written before the grids (%s)\n', datestr(now));
        for r = 1:nr, o2(fid, '%-34s rho* = %.4f rad\n', runs{r,1}, PR(r)); end
        fclose(fid);
        rg = 0.030:0.005:0.150; NT = 10;
        [rr, jj, tt] = ndgrid(1:nr, 1:numel(rg), 1:NT); rr = rr(:); jj = jj(:); tt = tt(:);
        V = zeros(numel(rr), 2);
        parfor q = 1:numel(rr)
            Sq = set_funnel(S, rg(jj(q))*ones(S.n,1)); Sq.kappa(1) = runs{rr(q),2}; Sq.umax = runs{rr(q),3};
            L = sim3(1, Sq, make_trial3(Sq, 5000+tt(q)), struct('aw',0));
            V(q,:) = [~all(isfinite(L.e(:))) || any(any(abs(L.e) >= Sq.RHO1)), rmse_n(L)];
        end
        fid = fopen(fullfile(RESDIR,'three_link_diag.txt'),'w');
        o2(fid, 'Three-link gap diagnostic (protocol in three_link_diag_protocol.md); fixed funnel, seeds 5001-%d\n%-34s', 5000+NT, 'rho_inf');
        o2(fid, '%6.3f', rg); o2(fid, '\n');
        RES = zeros(nr, 4);
        for r = 1:nr
            OUT = zeros(1, numel(rg)); for j = 1:numel(rg), OUT(j) = sum(V(rr==r & jj==j, 1)); end
            k = find(cumsum(OUT(end:-1:1)) > 0, 1);
            if isempty(k), W = rg(1); elseif k > 1, W = rg(end-k+2); else, W = NaN; end
            m = V(rr==r & jj==numel(rg), :); RES(r,:) = [PR(r), W, W/PR(r), 1e3*mean(m(m(:,1)==0, 2))];
            o2(fid, '%-34s', runs{r,1}); o2(fid, '%6d', OUT); o2(fid, '\n');
        end
        o2(fid, '\n%-34s %9s %16s %9s %18s\n', 'run', 'rho*', 'observed', 'W/rho*', 'RMSE at 0.150 [mrad]');
        for r = 1:nr
            o2(fid, '%-34s %9.4f    (%.3f, %.3f] %9.2f %18.1f\n', runs{r,1}, RES(r,1), RES(r,2)-0.005, RES(r,2), RES(r,3), RES(r,4));
        end
        fclose(fid);
    otherwise
        error('set STAGE to check, pred0, tune, pred, mc, grid, gridx or diag');
end
end

%% ---------------- setup ----------------
function S = setup3()
    S.n = 3; S.Ts = 1e-3; S.T = 12; S.t = 0:S.Ts:S.T; S.N = numel(S.t);
    P.m = [1.5;1.2;0.6]; P.l = [0.50;0.44;0.30]; P.lc = [0.25;0.22;0.15]; P.I = [0.12;0.10;0.03];
    P.g = 9.81; P.K = [300;280;200]; P.b = [0.80;0.70;0.50]; P.Jm = [0.50;0.40;0.25]; P.bm = [0.50;0.40;0.30];
    S.P = P; S.K0 = P.K; S.Jm = P.Jm; S.Bm = P.bm; S.B0 = P.b;
    S = set_reference3(S);
    S.mp_nom = @(tk) 0.8*(tk>=3&tk<7)+1.5*(tk>=7&tk<10)+1.1*(tk>=10);
    S.rho0 = 0.5*ones(3,1); S.ell = ones(3,1);
    S.k1 = 6*ones(3,1); S.kap2 = 20; S.lam = 0.2*ones(3,1);
    S.gam_m = 0.5; S.Gam_K = 3e3*ones(3,1); S.sig = 0.05;
    S.mp_lo = 0; S.mp_hi = 2.0; S.K_lo = 0.9*S.K0; S.K_hi = 1.1*S.K0;
    S.kp = 400; S.kv = 40; S.wf = 60;
    S.d1 = 1.2; S.d2 = 2.0; S.d3 = 0.5; S.et_sig = 0.05; S.et_eps0 = 0.3; S.dK = 1.0;
    S.umax = 60; S.tau_lp = 0.004;
    S.Kp = diag([70 65 65]); S.Ki = diag([12 10 10]); S.Kd = diag([18 15 15]); S.ei_max = 3.0;
    S.k1_bs = [10;8;8]; S.k2_bs = [11;9;9];
    S.K1p = 6*ones(3,1); S.K2p = 10*ones(3,1); S.kd_p = 6.0;
    S.aw = 1; S.aw_a = 0.1; S.aw_b = 0.3; S.aw_thr = 1.0; S.aw_cap = 1;
    S.kappa = ones(1,6);                      % bandwidth factor, indexed by controller (1, 2, 4, 6)
    S.qn = 0.005; S.thn = 0.0005; S.vqn = 0.002; S.vthn = 0.0005; S.lp_v = 0.60;
    S.dist_amp = 2.0; S.dist_freqs = [2 5 8]; S.dist_phases = [0 pi/3 pi/6];
    S = set_funnel(S, 0.08*ones(3,1));
end

function S = set_reference3(S)
    % joints 1 and 2 as in FJ_PPC_ETC_v2.m; joint 3: 0.4 sin(1.3 t) + 0.2 cos(2.1 t)
    tb = 0.8; t = S.t; s = min(t/tb,1);
    phi = 10*s.^3-15*s.^4+6*s.^5; dphi = (30*s.^2-60*s.^3+30*s.^4)/tb.*(t<tb);
    ddphi = (60*s-180*s.^2+120*s.^3)/tb^2.*(t<tb);
    f = [0.6*sin(1.5*t)+0.3*sin(0.9*t); 0.5*cos(1.2*t)+0.25*sin(1.8*t); 0.4*sin(1.3*t)+0.2*cos(2.1*t)];
    df = [0.9*cos(1.5*t)+0.27*cos(0.9*t); -0.6*sin(1.2*t)+0.45*cos(1.8*t); 0.52*cos(1.3*t)-0.42*sin(2.1*t)];
    ddf = [-1.35*sin(1.5*t)-0.243*sin(0.9*t); -0.72*cos(1.2*t)-0.81*sin(1.8*t); -0.676*sin(1.3*t)-0.882*cos(2.1*t)];
    S.QD = phi.*f; S.DQD = dphi.*f + phi.*df; S.DDQD = ddphi.*f + 2*dphi.*df + phi.*ddf;
end

function S = set_funnel(S, rhoi)
    t = S.t; S.rhoi = rhoi;
    S.RHO1   = (S.rho0-S.rhoi).*exp(-S.ell.*t)+S.rhoi;
    S.DRHO1  = -S.ell.*(S.rho0-S.rhoi).*exp(-S.ell.*t);
    S.DDRHO1 = S.ell.^2.*(S.rho0-S.rhoi).*exp(-S.ell.*t);
end

function S = scale3(S, c, k)
    switch c
        case 1, S.k1 = k*S.k1; S.kap2 = k*S.kap2; S.lam = k^2*S.lam;
        case 2, S.Kd = k*S.Kd; S.Kp = k^2*S.Kp; S.Ki = k^3*S.Ki;
        case 4, S.k1_bs = k*S.k1_bs; S.k2_bs = k*S.k2_bs;
        case 6, S.K1p = k*S.K1p; S.K2p = k*S.K2p; S.kd_p = k*S.kd_p;
    end
end

function TR = make_trial3(S, seed)
    rs = RandStream('mt19937ar','Seed',seed+100); n = S.n; P = S.P; Pt = P;
    Pt.m = P.m.*(1+[0.08;0.10;0.10].*(2*rand(rs,n,1)-1));
    Pt.K = P.K.*(1+0.08*(2*rand(rs,n,1)-1));
    Pt.b = P.b.*(1+0.15*(2*rand(rs,n,1)-1));
    damp = S.dist_amp*(0.7+0.6*rand(rs)); ph = S.dist_phases+0.5*(2*rand(rs,1,3)-1);
    pl = 1+0.12*(2*rand(rs)-1);
    TR.Pt = Pt; TR.MP = pl*S.mp_nom(S.t);
    TR.TD = zeros(n,S.N);
    for i = 1:3, TR.TD = TR.TD + (damp/3)*sin(2*pi*S.dist_freqs(i)*S.t+ph(i)).*ones(n,1); end
    q0 = 0.08*(-1).^((0:n-1)') + 0.02*(2*rand(rs,n,1)-1);
    TR.x0 = [q0; 0.02*(2*rand(rs,n,1)-1); q0; zeros(n,1)];
    TR.NQ  = S.qn*randn(rs,n,S.N);  TR.NVQ  = S.vqn*randn(rs,n,S.N);
    TR.NTH = S.thn*randn(rs,n,S.N); TR.NVTH = S.vthn*randn(rs,n,S.N);
end

%% ---------------- closed loop ----------------
function L = sim3(c, S, TR, opt)
    warning('off','MATLAB:nearlySingularMatrix'); warning('off','MATLAB:singularMatrix');
    warning('off','MATLAB:illConditionedMatrix');
    n = S.n; S = scale3(S, c, S.kappa(c));
    trig = 'none'; if c == 1, trig = 'abs'; elseif c == 6, trig = 'rel'; end
    aw = (c == 1) && S.aw; if isfield(opt,'aw'), aw = aw && opt.aw; end
    eta = zeros(n,1); deta = zeros(n,1); uprev = zeros(n,1);
    N = S.N; Ts = S.Ts; P = S.P; Pt = TR.Pt;
    iq = 1:n; iv = n+(1:n); it = 2*n+(1:n); iw = 3*n+(1:n);
    X = zeros(4*n,N); X(:,1) = TR.x0;
    L.e = zeros(n,N); L.sat = false(1,N); L.trig = false(1,N); L.chi = zeros(n,N);
    vqf = TR.x0(iv); uf = zeros(n,1); th_h = zeros(n,1); aq_h = zeros(n,1); K_h = S.K0;
    df = zeros(n,1); dfd = zeros(n,1); mph = 0; Kh = S.K0; ei = zeros(n,1);
    for k = 1:N-1
        tk = S.t(k); x = X(:,k); first = (k==1);
        qd = S.QD(:,k); dqd = S.DQD(:,k); ddqd = S.DDQD(:,k);
        qm = x(iq)+TR.NQ(:,k); dqm = x(iv)+TR.NVQ(:,k);
        thm = x(it)+TR.NTH(:,k); dthm = x(iw)+TR.NVTH(:,k);
        vqf = (1-S.lp_v)*vqf + S.lp_v*dqm; dq = vqf;
        e = qm-qd; de = dq-dqd; r1 = S.RHO1(:,k); dr1 = S.DRHO1(:,k);
        Ku = S.K0; custom = false;
        switch c
            case 1   % proposed
                ra = r1 + eta;
                xi1 = clampxi(e./ra); eps1 = atanh(xi1); R1 = 1./(ra.*(1-xi1.^2));
                if aw, deta = -S.aw_a*(1-xi1.^2).*eta + S.aw_b*max(0, abs(uprev) - S.aw_thr*S.umax); end
                dra = dr1 + deta;
                zeta1 = xi1.*dr1; gx = (1-xi1.^2).*eps1;
                alpha = dqd + zeta1 - S.k1.*ra.*gx;
                dxi1 = (de - xi1.*dra)./ra;
                dalpha = ddqd + dxi1.*dr1 + xi1.*S.DDRHO1(:,k) - S.k1.*(dra.*gx + ra.*(1-2*xi1.*eps1).*dxi1);
                z = dq - alpha;
                mh = P.m; mh(n) = mh(n) + mph; [Mh,Ch,Gh] = dyn_n(qm,dq,mh,P,true);
                tau_fb = -S.lam.*R1.*eps1 - S.kap2*(Mh*z);
                tau_s = Mh*dalpha + Ch*alpha + Gh + S.B0.*dq + tau_fb;
                a_q = dalpha + Mh\tau_fb;
                Yp = payload_reg_n(qm,dq,dalpha,alpha,P);
                mph = min(max(mph + Ts*(-S.gam_m*(Yp.'*z) - S.sig*mph), S.mp_lo), S.mp_hi);
                Kh = min(max(Kh + Ts*(S.Gam_K.*(tau_s./Kh).*z - S.sig*(Kh-S.K0)), S.K_lo), S.K_hi);
                L.chi(:,k) = eta;
                eta = min(S.aw_cap*S.rhoi, max(0, eta + Ts*deta));
                Ku = Kh; custom = true;
            case 2   % PID + anti-windup
                ei = max(-S.ei_max,min(S.ei_max,ei+e*Ts));
                a_ff = ddqd-(S.Kp*e+S.Kd*de+S.Ki*ei);
            case 4   % backstepping
                z1 = e; z2 = de+S.k1_bs.*z1; a_ff = ddqd-S.k1_bs.*de-z1-S.k2_bs.*z2;
            case 6   % ET-PPC
                xi6 = clampxi(e./r1); eps6 = atanh(xi6); R6 = 1./(r1.*(1-xi6.^2));
                alpha6 = dqd + xi6.*dr1 - (S.K1p.*eps6)./R6; z6 = dq-alpha6;
                a_ff = ddqd - R6.*eps6 - S.K2p.*z6 - S.kd_p*de;
        end
        if ~custom
            [M,C,G] = dyn_n(qm,dq,P.m,P,true);
            tau_s = M*a_ff + C*dq + G + S.B0.*dq; a_q = a_ff;
        end
        fireK = max(abs(Ku-K_h)) >= S.dK;
        switch trig
            case 'abs', fireT = norm(th_h-tau_s) >= S.d1 + S.d2*exp(-S.d3*tk);
            case 'rel', fireT = norm(th_h-tau_s) >= S.et_sig*norm(tau_s) + S.et_eps0;
            otherwise,  fireT = true;
        end
        if first || fireT || fireK, th_h = tau_s; aq_h = a_q; K_h = Ku; L.trig(k) = true; end
        dstar = th_h./K_h; thstar = qm + dstar;
        if first, df = dstar; dfd = zeros(n,1); end
        dfdd = S.wf^2*(dstar-df) - 2*S.wf*dfd;
        u = K_h.*(thm-qm) + S.Bm.*dthm + S.Jm.*(aq_h + dfdd - S.kp*(thm-thstar) - S.kv*(dthm-dq-dfd));
        df = df + Ts*dfd; dfd = dfd + Ts*dfdd;
        uc = min(S.umax,max(-S.umax,u)); L.sat(k) = any(abs(u)>S.umax); uprev = u;
        uf = uf + (Ts/S.tau_lp)*(uc-uf);
        L.e(:,k) = x(iq)-qd;
        X(:,k+1) = rk4_n(x, uf, Ts, Pt, TR.MP(k), TR.TD(:,k), n);
        if ~all(isfinite(X(:,k+1))) || max(abs(X(iq,k+1)-S.QD(:,k+1))) > 5
            L.e(:,k+1:N) = NaN; return               % diverged: stop early
        end
    end
    L.e(:,N) = X(iq,N)-S.QD(:,N); L.chi(:,N) = eta;
end

function r = rmse_n(L), r = sum(sqrt(mean(L.e.^2, 2))); end
function x = clampxi(x), x = max(-1+1e-9, min(1-1e-9, x)); end

function xn = rk4_n(x,u,Ts,P,mp,td,n)
    f = @(xx) fdyn_n(xx,u,P,mp,td,n);
    k1 = f(x); k2 = f(x+Ts/2*k1); k3 = f(x+Ts/2*k2); k4 = f(x+Ts*k3);
    xn = x + (Ts/6)*(k1+2*k2+2*k3+k4);
end

function dx = fdyn_n(x,u,P,mp,td,n)
    q = x(1:n); dq = x(n+1:2*n); th = x(2*n+1:3*n); dth = x(3*n+1:4*n);
    m = P.m; m(n) = m(n) + mp; [M,C,G] = dyn_n(q,dq,m,P,true);
    ts = P.K.*(th-q);
    ddq = M\(ts - C*dq - G - P.b.*dq + td);
    ddth = (u - ts - P.bm.*dth)./P.Jm;
    dx = [dq; ddq; dth; ddth];
end

%% ---------------- planar n-link dynamics ----------------
function [M,C,G] = dyn_n(q,dq,m,P,withI)
    % M(q) dq' + C(q,dq) dq + G(q) for a planar n-link arm in the vertical
    % plane; centre of mass of link i at lc_i along it; C from the
    % Christoffel symbols, so that M' - 2C is skew-symmetric.
    n = numel(q); ph = cumsum(q); sp = sin(ph); cp = cos(ph);
    M = zeros(n); G = zeros(n,1); dM = zeros(n,n,n);
    for i = 1:n
        J = zeros(2,n);
        for j = 1:i
            v = P.lc(i)*[-sp(i); cp(i)];
            for a = j:i-1, v = v + P.l(a)*[-sp(a); cp(a)]; end
            J(:,j) = v;
        end
        M = M + m(i)*(J.'*J);
        if withI, M(1:i,1:i) = M(1:i,1:i) + P.I(i); end
        G = G + m(i)*P.g*J(2,:).';
        for l = 1:i
            dJ = zeros(2,n);
            for j = 1:i
                v = P.lc(i)*[-cp(i); -sp(i)];
                for a = max(j,l):i-1, v = v + P.l(a)*[-cp(a); -sp(a)]; end
                dJ(:,j) = v;
            end
            dM(:,:,l) = dM(:,:,l) + m(i)*(dJ.'*J + J.'*dJ);
        end
    end
    A1 = zeros(n); B = zeros(n);
    for i = 1:n, A1 = A1 + dq(i)*dM(:,:,i); B(:,i) = dM(:,:,i)*dq; end
    C = 0.5*(A1 + B - B.');
end

function Y = payload_reg_n(q,dq,acc,vel,P)
    % payload regressor: point mass at the centre of mass of the last link
    n = numel(q); e = zeros(n,1); e(n) = 1;
    [M1,C1,G1] = dyn_n(q,dq,e,P,false);
    Y = M1*acc + C1*vel + G1;
end

%% ---------------- narrowest funnel (Proposition 1) ----------------
function rc = predicted_width_n(S, c)
    phases = [0 3; 3 7; 7 10; 10 S.T]; mps = [0 0.8 1.5 1.1]; n = S.n;
    g = linspace(-0.8, 0.8, 9);
    if n == 2, QG = [zeros(1,9); g];
    else, [a, b] = ndgrid(g, g); QG = [zeros(1,numel(a)); a(:).'; b(:).']; end
    rc = 0;
    for j = 1:4
        rj = 0;
        for k = 1:size(QG,2), rj = max(rj, crit_rho_n(S, c, mps(j), QG(:,k))); end
        te = phases(j,2); E = exp(-S.ell(1)*te);
        rc = max(rc, (rj - S.rho0(1)*E)/(1 - E));
    end
end

function rc = crit_rho_n(S, c, mp, q)
    f = @(r) max(real(eig(lin_A_n(S, c, mp, r, q))));
    lo = 0.005; hi = 0.5;
    if f(hi) > 0, rc = NaN; return; end
    if f(lo) <= 0, rc = 0; return; end
    for it = 1:50, mid = sqrt(lo*hi); if f(mid) > 0, lo = mid; else, hi = mid; end, end
    rc = hi;
end

function A = lin_A_n(S, c, mp, rho, q)
    % linearized closed loop, as lin_A_gf of FJ_PPC_ETC_v2.m (xi = 0)
    S = scale3(S, c, S.kappa(c)); P = S.P; n = S.n; I = eye(n);
    m = P.m; m(n) = m(n) + mp; M = dyn_n(q, zeros(n,1), m, P, true);
    K = diag(S.K0); J = diag(S.Jm); b = diag(S.B0); B = diag(S.Bm);
    switch c
        case 1
            Mh = M; K1 = diag(S.k1); Sf = diag(S.lam)/rho^2;
            Te = -(Sf + S.kap2*Mh*K1); Tv = -(Mh*K1 + S.kap2*Mh - b);
            Ae = -(Mh\Sf + S.kap2*K1); Av = -(K1 + S.kap2*I);
        case 6
            Mh = dyn_n(q, zeros(n,1), P.m, P, true);
            ae = -(I/rho^2 + diag(S.K2p.*S.K1p)); av = -(diag(S.K2p) + S.kd_p*I);
            Te = Mh*ae; Tv = Mh*av + b; Ae = ae; Av = av;
    end
    ie = 1:n; iv = n+(1:n); it = 2*n+(1:n); iw = 3*n+(1:n); id = 4*n+(1:n); idd = 5*n+(1:n); iu = 6*n+(1:n);
    A = zeros(7*n); De = K\Te; Dv = K\Tv;
    A(ie,iv) = I; A(iv,ie) = -M\K; A(iv,it) = M\K; A(iv,iv) = -M\b;
    A(it,iw) = I; A(iw,ie) = J\K; A(iw,it) = -J\K; A(iw,iw) = -J\B; A(iw,iu) = J\I;
    Fe = S.wf^2*De; Fv = S.wf^2*Dv; Fd = -S.wf^2*I; Fdd = -2*S.wf*I;
    A(id,idd) = I; A(idd,ie) = Fe; A(idd,iv) = Fv; A(idd,id) = Fd; A(idd,idd) = Fdd;
    U = zeros(n, 7*n);
    U(:,ie) = -K + J*(Ae + Fe + S.kp*I + S.kp*De); U(:,iv) = J*(Av + Fv + S.kv*I + S.kp*Dv);
    U(:,it) = K - J*S.kp; U(:,iw) = B - J*S.kv; U(:,id) = J*Fd; U(:,idd) = J*(Fdd + S.kv*I);
    A(iu,:) = U/S.tau_lp; A(iu,iu) = A(iu,iu) - I/S.tau_lp;
end

%% ---------------- checks ----------------
function self_check(RESDIR)
    fid = fopen(fullfile(RESDIR,'three_link_check.txt'),'w');
    % (1) n = 2 against the two-link model of FJ_PPC_ETC_v2.m
    P2.m = [1.5;1.2]; P2.l = [0.50;0.44]; P2.lc = [0.25;0.22]; P2.I = [0.12;0.10]; P2.g = 9.81;
    rs = RandStream('mt19937ar','Seed',1); err = 0;
    for k = 1:200
        q = 2*rand(rs,2,1)-1; dq = 2*rand(rs,2,1)-1; acc = 2*rand(rs,2,1)-1; vel = 2*rand(rs,2,1)-1;
        mp = 2*rand(rs);
        [M,C,G] = dyn_n(q,dq,P2.m + [0;mp],P2,true); [Mr,Cr,Gr] = dyn2_ref(q,dq,P2.m(1),P2.m(2)+mp,P2);
        Y = payload_reg_n(q,dq,acc,vel,P2); Yr = preg2_ref(q,dq,acc,vel,P2);
        err = max([err, max(abs(M(:)-Mr(:))), max(abs(C(:)-Cr(:))), max(abs(G-Gr)), max(abs(Y-Yr))]);
    end
    o2(fid, 'n = 2 against the two-link model: max abs difference %.3g (M, C, G, payload regressor, 200 random points)\n', err);
    % (2) n = 3: M' - 2C skew-symmetric, G = dU/dq, payload regressor = dM/dm_3 terms
    S = setup3(); P = S.P; sk = 0; gg = 0; h = 1e-6;
    for k = 1:200
        q = 2*rand(rs,3,1)-1; dq = 2*rand(rs,3,1)-1;
        [M,C] = dyn_n(q,dq,P.m,P,true);
        Mp = dyn_n(q+h*dq,dq,P.m,P,true); Mm = dyn_n(q-h*dq,dq,P.m,P,true); Md = (Mp-Mm)/(2*h);
        N = Md - 2*C; sk = max(sk, max(max(abs(N + N.'))));
        [~,~,G] = dyn_n(q,dq,P.m,P,true); Ug = zeros(3,1);
        for j = 1:3, ej = zeros(3,1); ej(j) = h; Ug(j) = (potn(q+ej,P) - potn(q-ej,P))/(2*h); end
        gg = max(gg, max(abs(G - Ug)));
    end
    o2(fid, 'n = 3: max |(M'' - 2C) + (M'' - 2C)''| = %.3g; max |G - dU/dq| = %.3g (finite differences, 200 points)\n', sk, gg);
    % (3) two-link prediction of the narrowest funnel with this code
    S2 = S; S2.n = 2; S2.P = P2; S2.P.K = [300;280]; S2.P.b = [0.80;0.70]; S2.P.Jm = [0.50;0.40]; S2.P.bm = [0.50;0.40];
    S2.K0 = S2.P.K; S2.Jm = S2.P.Jm; S2.Bm = S2.P.bm; S2.B0 = S2.P.b;
    S2.k1 = [6;6]; S2.lam = [0.2;0.2]; S2.rho0 = [0.5;0.5]; S2.ell = [1;1];
    o2(fid, 'two-link prediction with this code: %.4f rad (FJ_PPC_ETC_v2.m: 0.0509)\n', predicted_width_n(S2, 1));
    fclose(fid);
end

function U = potn(q,P)
    ph = cumsum(q); y = 0; U = 0;
    for i = 1:numel(q)
        U = U + P.m(i)*P.g*(y + P.lc(i)*sin(ph(i)));
        y = y + P.l(i)*sin(ph(i));
    end
end

function [M,C,G] = dyn2_ref(q,dq,m1,m2,P)
    % two-link model of FJ_PPC_ETC_v2.m (robot_dynamics), with l1 = P.l(1)
    l1 = P.l(1); lc1 = P.lc(1); lc2 = P.lc(2); I1 = P.I(1); I2 = P.I(2);
    c2 = cos(q(2)); s2 = sin(q(2));
    M11 = m1*lc1^2+I1+m2*(l1^2+lc2^2+2*l1*lc2*c2)+I2;
    M12 = m2*(lc2^2+l1*lc2*c2)+I2; M22 = m2*lc2^2+I2;
    M = [M11 M12; M12 M22]; h = -m2*l1*lc2*s2;
    C = [h*dq(2), h*(dq(1)+dq(2)); -h*dq(1), 0];
    G = [(m1*lc1+m2*l1)*P.g*cos(q(1))+m2*lc2*P.g*cos(q(1)+q(2)); m2*lc2*P.g*cos(q(1)+q(2))];
end

function Y = preg2_ref(q,dq,acc,vel,P)
    l1 = P.l(1); lc2 = P.lc(2); c2 = cos(q(2)); s2 = sin(q(2));
    M1 = [l1^2+lc2^2+2*l1*lc2*c2, lc2^2+l1*lc2*c2; lc2^2+l1*lc2*c2, lc2^2];
    h = -l1*lc2*s2; C1 = [h*dq(2), h*(dq(1)+dq(2)); -h*dq(1), 0];
    G1 = [l1*P.g*cos(q(1))+lc2*P.g*cos(q(1)+q(2)); lc2*P.g*cos(q(1)+q(2))];
    Y = M1*acc + C1*vel + G1;
end

function o2(fid, varargin), fprintf(fid, varargin{:}); fprintf(varargin{:}); end
