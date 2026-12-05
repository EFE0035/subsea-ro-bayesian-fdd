%% ========================================================================
%  COMPANION VERIFICATION SCRIPT: WEIBULL SENSITIVITY, COVARIANCE GEOMETRY,
%  EXACT AR(1) VS. NAIVE I.I.D. STRESS TEST & OBSERVATION WINDOW SWEEP
%  Author: Efe Ozata | Repo: https://github.com/EFE0035/subsea-ro-bayesian-fdd
% =========================================================================
clear; clc; close all; rng(123);

%% 1. WEIBULL RELIABILITY & COMPETING-RISK PRIOR SENSITIVITY (FIG. 5)
lam_stall = 1.8 / 8760;
t_yr = linspace(0.05, 6.0, 400); t_hr = t_yr * 8760;
betas = [3.0, 2.5, 2.5, 2.0];
etas  = [19620, 35040, 49000, 69000];
names = {'BSEE Pump Proxy', 'OceanWell 4-yr', 'Primary Baseline', 'Upper SWRO'};

fprintf('--- WEIBULL SENSITIVITY SUMMARY ---\n');
for m = 1:4
    mttf_yr = (etas(m) * gamma(1 + 1/betas(m))) / 8760;
    h_grid  = (betas(m)/etas(m)) * ((linspace(0.5,5.0,10000)*8760)/etas(m)).^(betas(m)-1);
    p0_mean = mean(h_grid ./ (h_grid + lam_stall)) * 100;
    h_3yr   = (betas(m)/etas(m)) * ((3*8760)/etas(m))^(betas(m)-1);
    p0_3yr  = h_3yr / (h_3yr + lam_stall) * 100;
    fprintf('%-18s | beta=%.1f | eta=%5.0fh | MTTF=%.2f yr | P0(3yr)=%.2f%% | Mean P0=%.2f%%\n', ...
            names{m}, betas(m), etas(m), mttf_yr, p0_3yr, p0_mean);
end

%% 2. COVARIANCE POSITIVE-DEFINITENESS & 3D MAHALANOBIS CHECK (FIG. 6)
Q0 = 3785; S0 = 39.0; dP0 = 0.40;
mu1 = [Q0*(1-0.12); S0; dP0*(1+0.125)];
mu2 = [Q0*(1-0.118); S0+2.6; dP0*(1+0.01)];
R_s = diag([(0.01*Q0)^2, 0.0025^2, 0.002^2]);
sp1 = [0.045*Q0, 1.50, 0.042]; sp2 = [0.045*Q0, 2.00, 0.042];
C1  = [1 0 -0.80; 0 1 0; -0.80 0 1];
C2  = [1 -0.85 0.10; -0.85 1 0; 0.10 0 1];
Sigma1 = diag(sp1)*C1*diag(sp1) + R_s;
Sigma2 = diag(sp2)*C2*diag(sp2) + R_s;
invS1 = inv(Sigma1); invS2 = inv(Sigma2);
logDet1 = log(det(Sigma1)); logDet2 = log(det(Sigma2));
L1 = chol(Sigma1,'lower'); L2 = chol(Sigma2,'lower');

dm = mu1 - mu2;
fprintf('\nUnivariate Q_p sep = %.4f sigma | 3D Mahalanobis = %.2f (S1), %.2f (S2)\n', ...
        abs(dm(1))/sqrt(Sigma1(1,1)), sqrt(dm'*invS1*dm), sqrt(dm'*invS2*dm));

%% 3. EXACT AR(1) VS. NAIVE I.I.D. STRESS TEST ACROSS PHI (FIG. 7A)
N_MC = 25000; tau_th = 0.468; L_II = 602093;
phis = [0.00, 0.25, 0.50, 0.70, 0.85];
ages = (0.5 + 4.5*rand(N_MC,1))*8760;
ht   = (2.5/49000)*(ages/49000).^1.5;
P0   = ht ./ (ht + lam_stall);
isA1 = rand(N_MC,1) < P0;

% Pre-generate Aegean Rayleigh WoW false-alarm costs
C_FP = zeros(N_MC,1);
for i = 1:N_MC
    w = 0; wd = 0;
    while wd < 3 && w < 14
        if 1.069*sqrt(-2*log(max(rand,1e-12))) <= 2.0, wd = wd+1; else, w = w+1; end
    end
    C_FP(i) = 240000 + (3 + w)*80000;
end

fprintf('\n--- EXACT AR(1) VS. NAIVE I.I.D. STRESS TEST (T = 6 h) ---\n');
for p_idx = 1:length(phis)
    ph = phis(p_idx); sp = sqrt(1 - ph^2); vp = 1 - ph^2;
    p_ex = zeros(N_MC,1); p_nv = zeros(N_MC,1);
    for i = 1:N_MC
        lo_e = log(P0(i)/(1-P0(i))); lo_n = lo_e;
        e = randn(3,1); yp = zeros(3,1);
        for t = 1:6
            if t > 1, e = ph*e + sp*randn(3,1); end
            if isA1(i), y = mu1 + L1*e; else, y = mu2 + L2*e; end
            d1 = y - mu1; d2 = y - mu2;
            ll1_n = -0.5*(logDet1 + d1'*(invS1*d1));
            ll2_n = -0.5*(logDet2 + d2'*(invS2*d2));
            lo_n  = max(min(lo_n + (ll1_n - ll2_n), 20), -20);
            if t == 1
                lo_e = max(min(lo_e + (ll1_n - ll2_n), 20), -20);
            else
                r1 = d1 - ph*(yp - mu1); r2 = d2 - ph*(yp - mu2);
                ll1_e = -0.5*(logDet1 + (r1'*(invS1*r1))/vp);
                ll2_e = -0.5*(logDet2 + (r2'*(invS2*r2))/vp);
                lo_e  = max(min(lo_e + (ll1_e - ll2_e), 20), -20);
            end
            yp = y;
        end
        p_ex(i) = 1/(1+exp(-lo_e)); p_nv(i) = 1/(1+exp(-lo_n));
    end
    c_e = mean((p_ex>=tau_th & ~isA1).*C_FP + (p_ex<tau_th & isA1)*L_II)/1000;
    c_n = mean((p_nv>=tau_th & ~isA1).*C_FP + (p_nv<tau_th & isA1)*L_II)/1000;
    fprintf('phi=%.2f | Exact AR(1): $%.2fk | Naive iid: $%.2fk (%.2fx)\n', ph, c_e, c_n, c_n/c_e);
end

%% 4. OBSERVATION WINDOW LENGTH T_OBS SWEEP (FIG. 7B, phi = 0.50)
T_list = [1, 2, 3, 4, 6, 8, 12];
ph = 0.50; sp = sqrt(1 - ph^2); vp = 1 - ph^2;
lo_run = log(P0 ./ (1 - P0));
e_mat  = randn(N_MC, 3);
yp_mat = zeros(N_MC, 3);
nA1_st = sum(isA1); nA2_st = sum(~isA1);
thr_p  = linspace(1, 0, 250);

fprintf('\n--- OBSERVATION WINDOW T_OBS TRADE-OFF (phi = 0.50) ---\n');
for t = 1:12
    if t > 1, e_mat = ph * e_mat + sp * randn(N_MC, 3); end
    for i = 1:N_MC
        if isA1(i), y = mu1 + L1*e_mat(i,:)'; else, y = mu2 + L2*e_mat(i,:)'; end
        d1 = y - mu1; d2 = y - mu2;
        if t == 1
            ll1 = -0.5*(logDet1 + d1'*(invS1*d1));
            ll2 = -0.5*(logDet2 + d2'*(invS2*d2));
        else
            r1 = d1 - ph*(yp_mat(i,:)' - mu1);
            r2 = d2 - ph*(yp_mat(i,:)' - mu2);
            ll1 = -0.5*(logDet1 + (r1'*(invS1*r1))/vp);
            ll2 = -0.5*(logDet2 + (r2'*(invS2*r2))/vp);
        end
        lo_run(i)   = max(min(lo_run(i) + (ll1 - ll2), 20), -20);
        yp_mat(i,:) = y';
    end
    if ismember(t, T_list)
        pt = 1 ./ (1 + exp(-lo_run));
        ct = mean((pt>=tau_th & ~isA1).*C_FP + (pt<tau_th & isA1)*L_II)/1000;
        ft = sum(pt>=tau_th & ~isA1) / nA2_st * 100;
        fpr_v = zeros(1, 250); tpr_v = zeros(1, 250);
        for k = 1:250
            fpr_v(k) = sum(pt >= thr_p(k) & ~isA1) / nA2_st;
            tpr_v(k) = sum(pt >= thr_p(k) &  isA1) / nA1_st;
        end
        auc_t = trapz(fpr_v, tpr_v);
        fprintf('T = %2d h | Exact Cost = $%.2fk | ROC-AUC = %.4f | FPR = %.3f%%\n', t, ct, auc_t, ft);
    end
end
