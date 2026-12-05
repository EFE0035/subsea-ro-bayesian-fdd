%% ========================================================================
%  SUBSEA REVERSE OSMOSIS (500 m): EXACT AR(1) MULTIVARIATE RECURSIVE
%  BAYESIAN FAULT DETECTION & RAYLEIGH WAVE-DEPENDENT COST OPTIMIZATION
%  Author : Efe Ozata | Dept. of Electrical & Electronics Engineering, Yasar University
%  Repo   : https://github.com/EFE0035/subsea-ro-bayesian-fdd
%  Primary Basin: Eastern Med / SE Aegean Sea (500 m)
%  Comparative Basins: Southern California (OceanWell) & Northern North Sea
% =========================================================================
clear; clc; close all;
rng(42); % Fixed seed for strict reproducibility

fprintf('=================================================================\n');
fprintf('  SUBSEA RO EXACT AR(1) RECURSIVE BAYESIAN SIMULATION (FINAL)    \n');
fprintf('=================================================================\n\n');

%% 1. VERIFIED PHYSICAL & ECONOMIC PARAMETERS (From Research Dossier)
Q0  = 3785;  % Nominal pod permeate flow [m^3/day] (1 MGD commercial pod)
S0  = 39.0;  % Ambient deep-sea salinity at 500 m, SE Aegean [PSU / g/L]
dP0 = 0.40;  % Clean 2-element subsea vessel feed-to-brine dP [bar]

% Hypothesis Mean Vectors y = [Q_p; S_ext; dP_fb]
mu0 = [Q0;                S0;        dP0];              % H0: Normal pelagic
mu1 = [Q0 * (1 - 0.12);   S0;        dP0 * (1 + 0.125)];% A1: Permanent fouling
mu2 = [Q0 * (1 - 0.118);  S0 + 2.6;  dP0 * (1 + 0.01)]; % A2: Brine stall

% Subsea Sensor Noise R (Omni +/-1%, Sea-Bird 0.0025 PSU, Rosemount 0.002 bar)
R_sens = diag([(0.01 * Q0)^2, 0.0025^2, 0.002^2]);

% Process Variability & Physical Correlation Matrices
sig_proc0 = [0.020 * Q0,  0.15,  0.015];
sig_proc1 = [0.045 * Q0,  1.50,  0.042];
sig_proc2 = [0.045 * Q0,  2.00,  0.042];

C0 = [ 1.00, -0.20,  0.20;
      -0.20,  1.00,  0.00;
       0.20,  0.00,  1.00];

C1 = [ 1.00,  0.00, -0.80;
       0.00,  1.00,  0.00;
      -0.80,  0.00,  1.00];

C2 = [ 1.00, -0.85,  0.10;
      -0.85,  1.00,  0.00;
       0.10,  0.00,  1.00];

Sigma0 = diag(sig_proc0) * C0 * diag(sig_proc0) + R_sens;
Sigma1 = diag(sig_proc1) * C1 * diag(sig_proc1) + R_sens;
Sigma2 = diag(sig_proc2) * C2 * diag(sig_proc2) + R_sens;

invS0 = inv(Sigma0); logDet0 = log(det(Sigma0));
invS1 = inv(Sigma1); logDet1 = log(det(Sigma1)); L1 = chol(Sigma1, 'lower');
invS2 = inv(Sigma2); logDet2 = log(det(Sigma2)); L2 = chol(Sigma2, 'lower');

% AR(1) Temporal Correlation Parameter
phi   = 0.50;
s_phi = sqrt(1 - phi^2);
v_phi = 1 - phi^2;

% Weibull Aging Prior Parameters (beta = 2.5, eta = 49,000 h)
beta_w    = 2.5;
eta_w     = 49000;
lam_stall = 1.8 / 8760; % Significant slack-tide anomaly rate [1/h]

% Offshore Intervention & Failure Economics (NREL 2024, DNV, DuPont)
C_vessel = 80000;  % Large AHTS + WROV charter day rate [USD/day]
C_mob    = 240000; % 3-day mob/demob lump sum [USD]
D_base   = 3;      % Base servicing duration [days]
Hs_lim   = 2.0;    % DNV-RP-H201 subsea crane splash-zone limit [m]
max_wow  = 14;     % Max Waiting-on-Weather cap [days]

% Incremental Type II Error Penalty (Missed Fouling -> Membrane Ruin)
N_elem     = 328;
C_elem     = 850;
C_mem      = N_elem * C_elem;              % $278,800
C_rev_loss = 90 * (0.25 * Q0) * 1.80;      % $153,293
C_emerg    = 170000;                       % Emergency pod overhaul
L_II       = C_mem + C_rev_loss + C_emerg; % $602,093

% Multi-Basin Rayleigh Wave Scale Parameters [m]
basin_names = {'Southern California (Santa Monica)', ...
               'SE Aegean Sea (Primary)', ...
               'Northern North Sea (Norway)'};
sigma_w_vec = [0.862, 1.069, 2.035];
idx_aegean  = 2;

%% 2. FIGURE 1: 24-HOUR 3-HYPOTHESIS EXACT AR(1) RECURSIVE BAYES (AEGEAN)
T_24       = 24;
t_age_demo = 3 * 8760;
h_demo     = (beta_w / eta_w) * (t_age_demo / eta_w)^(beta_w - 1);
P0_demo    = h_demo / (h_demo + lam_stall); % Exact 8.89%

% Theoretical Aegean Threshold
p_ex_aeg       = exp(-Hs_lim^2 / (2 * sigma_w_vec(idx_aegean)^2));
E_wow_aeg      = D_base * (p_ex_aeg / (1 - p_ex_aeg));
L_I_aeg_th     = C_mob + (D_base + E_wow_aeg) * C_vessel;
tau_opt_aeg_th = L_I_aeg_th / (L_I_aeg_th + L_II);

% 3-Hypothesis Tracking [H0, A1, A2] to cleanly capture recovery after h 6
logP_A1 = log([0.05; 0.95*P0_demo; 0.95*(1-P0_demo)]);
logP_A2 = log([0.05; 0.95*P0_demo; 0.95*(1-P0_demo)]);

P_post_A1  = zeros(1, T_24+1); P_post_A1(1) = exp(logP_A1(2));
P_post_A2  = zeros(1, T_24+1); P_post_A2(1) = exp(logP_A2(2));
Q_trace_A1 = zeros(1, T_24);   Q_trace_A2   = zeros(1, T_24);

e1 = randn(3,1); e2 = randn(3,1);
y1_prev = zeros(3,1); y2_prev = zeros(3,1);

for t = 1:T_24
    % Scenario A1: Persistent permanent fouling
    if t > 1, e1 = phi * e1 + s_phi * randn(3,1); end
    y1 = mu1 + L1 * e1;
    Q_trace_A1(t) = y1(1);

    if t == 1
        ll1 = [ -0.5*(logDet0 + (y1-mu0)'*(invS0*(y1-mu0)));
                -0.5*(logDet1 + (y1-mu1)'*(invS1*(y1-mu1)));
                -0.5*(logDet2 + (y1-mu2)'*(invS2*(y1-mu2))) ];
    else
        r0 = (y1-mu0) - phi*(y1_prev-mu0);
        r1 = (y1-mu1) - phi*(y1_prev-mu1);
        r2 = (y1-mu2) - phi*(y1_prev-mu2);
        ll1 = [ -0.5*(logDet0 + (r0'*(invS0*r0))/v_phi);
                -0.5*(logDet1 + (r1'*(invS1*r1))/v_phi);
                -0.5*(logDet2 + (r2'*(invS2*r2))/v_phi) ];
    end
    logP_A1 = logP_A1 + ll1;
    logP_A1 = logP_A1 - max(logP_A1);
    p1_vec  = exp(logP_A1) / sum(exp(logP_A1));
    logP_A1 = log(max(p1_vec, 1e-12));
    P_post_A1(t+1) = p1_vec(2);
    y1_prev = y1;

    % Scenario A2: Temporary slack-tide stall (h 1-6) then current resumes
    if t > 1, e2 = phi * e2 + s_phi * randn(3,1); end
    if t <= 6
        y2 = mu2 + L2 * e2;
    else
        decay  = exp(-0.40 * (t - 6));
        mu_rec = [Q0*(1 - 0.118*decay); S0 + 2.6*decay; dP0*(1 + 0.01*decay)];
        y2     = mu_rec + (0.35 + 0.65*decay) * (L2 * e2);
    end
    Q_trace_A2(t) = y2(1);

    if t == 1
        ll2 = [ -0.5*(logDet0 + (y2-mu0)'*(invS0*(y2-mu0)));
                -0.5*(logDet1 + (y2-mu1)'*(invS1*(y2-mu1)));
                -0.5*(logDet2 + (y2-mu2)'*(invS2*(y2-mu2))) ];
    else
        r0 = (y2-mu0) - phi*(y2_prev-mu0);
        r1 = (y2-mu1) - phi*(y2_prev-mu1);
        r2 = (y2-mu2) - phi*(y2_prev-mu2);
        ll2 = [ -0.5*(logDet0 + (r0'*(invS0*r0))/v_phi);
                -0.5*(logDet1 + (r1'*(invS1*r1))/v_phi);
                -0.5*(logDet2 + (r2'*(invS2*r2))/v_phi) ];
    end
    logP_A2 = logP_A2 + ll2;
    logP_A2 = logP_A2 - max(logP_A2);
    p2_vec  = exp(logP_A2) / sum(exp(logP_A2));
    logP_A2 = log(max(p2_vec, 1e-12));
    P_post_A2(t+1) = p2_vec(2);
    y2_prev = y2;
end

f1 = figure('Color','w','Units','pixels','Position',[80 80 1050 620]);
subplot(2,1,1);
plot(1:T_24, (1 - Q_trace_A1/Q0)*100, '-o', 'Color', [0.80 0.15 0.15], 'LineWidth', 1.9, 'MarkerSize', 4.5); hold on;
plot(1:T_24, (1 - Q_trace_A2/Q0)*100, '-s', 'Color', [0.10 0.45 0.75], 'LineWidth', 1.9, 'MarkerSize', 4.5);
yline(10, '--k', 'DuPont/ASTM 10% Static Flow Alarm', 'LineWidth', 1.4, ...
      'LabelHorizontalAlignment', 'right', 'LabelVerticalAlignment', 'top', 'HandleVisibility', 'off');
grid on; ylabel('Permeate Flow Decline (%)', 'FontSize', 10.5);
title('Fig. 1A: Ambiguous Permeate Flow Drop in SE Aegean Sea (500 m) — Why Univariate Alarms Fail', 'FontSize', 11.5);
legend('True A_1: Permanent Fouling', 'True A_2: Temporary Brine Stall (1–6 h)', 'Location', 'northwest', 'FontSize', 9.5);
xlim([1 T_24]); ylim([-6 26]);

subplot(2,1,2);
plot(0:T_24, P_post_A1*100, '-o', 'Color', [0.80 0.15 0.15], 'LineWidth', 2.2, 'MarkerSize', 4.5); hold on;
plot(0:T_24, P_post_A2*100, '-s', 'Color', [0.10 0.45 0.75], 'LineWidth', 2.2, 'MarkerSize', 4.5);
yline(tau_opt_aeg_th*100, '--', 'Color', [0.12 0.55 0.15], 'LineWidth', 1.8, 'HandleVisibility', 'off');
text(2.2, tau_opt_aeg_th*100 + 6.5, ...
     sprintf('Aegean Optimal Dispatch Threshold (\\tau^* = %.1f%%)', tau_opt_aeg_th*100), ...
     'Color', [0.12 0.55 0.15], 'FontSize', 9.5, 'FontWeight', 'bold');
grid on; xlabel('Observation Time After Anomaly Onset (Hours)', 'FontSize', 10.5);
ylabel('Posterior P(A_1 | Y_{1:t}) (%)', 'FontSize', 10.5);
title('Fig. 1B: Exact AR(1) 3D Recursive Bayesian Discrimination (Weibull Prior, Pod Age = 3 yr)', 'FontSize', 11.5);
legend('True A_1 (Correctly Triggers Dispatch)', 'True A_2 (Suppresses False Alarm)', 'Location', 'east', 'FontSize', 9.5);
xlim([0 T_24]); ylim([-5 108]);
save_clean_fig(f1, 'Fig1_TimeSeries_Aegean.png');

%% 3. 50,000-ITERATION MONTE CARLO WITH EXACT AR(1) INNOVATION BAYES
N_MC  = 50000;
T_obs = 6; % 6-hour observation window (semidiurnal tidal slack proxy)

true_state    = zeros(N_MC, 1);
post_1h       = zeros(N_MC, 1);
post_6h       = zeros(N_MC, 1);
flow_drop_pct = zeros(N_MC, 1);
priors_used   = zeros(N_MC, 1);

for i = 1:N_MC
    t_age = (0.5 + 4.5 * rand) * 8760;
    h_t   = (beta_w / eta_w) * (t_age / eta_w)^(beta_w - 1);
    P0    = h_t / (h_t + lam_stall);
    priors_used(i) = P0;

    is_A1 = (rand < P0);
    true_state(i) = is_A1;

    lo     = log(P0 / (1 - P0));
    e_ar   = randn(3,1);
    q_sum  = 0;
    y_prev = zeros(3,1);

    for t = 1:T_obs
        if t > 1
            e_ar = phi * e_ar + s_phi * randn(3,1);
        end
        if is_A1
            y = mu1 + L1 * e_ar;
        else
            y = mu2 + L2 * e_ar;
        end
        q_sum = q_sum + y(1);

        % Exact AR(1) Markovian conditional log-likelihood ratio
        if t == 1
            ll1 = -0.5 * (logDet1 + (y - mu1)' * (invS1 * (y - mu1)));
            ll2 = -0.5 * (logDet2 + (y - mu2)' * (invS2 * (y - mu2)));
        else
            r1  = (y - mu1) - phi * (y_prev - mu1);
            r2  = (y - mu2) - phi * (y_prev - mu2);
            ll1 = -0.5 * (logDet1 + (r1' * (invS1 * r1)) / v_phi);
            ll2 = -0.5 * (logDet2 + (r2' * (invS2 * r2)) / v_phi);
        end
        lo     = max(min(lo + (ll1 - ll2), 20), -20);
        y_prev = y;

        if t == 1
            post_1h(i) = 1 / (1 + exp(-lo));
        end
    end
    post_6h(i)       = 1 / (1 + exp(-lo));
    flow_drop_pct(i) = (1 - (q_sum / T_obs) / Q0) * 100;
end

%% 4. FIGURE 2: ROC CURVE COMPARISON (50,000 MONTE CARLO SCENARIOS)
n_pts    = 250;
thr_prob = linspace(1, 0, n_pts);
thr_flow = linspace(30, -5, n_pts);

fpr_uni = zeros(1, n_pts); tpr_uni = zeros(1, n_pts);
fpr_1h  = zeros(1, n_pts); tpr_1h  = zeros(1, n_pts);
fpr_6h  = zeros(1, n_pts); tpr_6h  = zeros(1, n_pts);

nA1 = sum(true_state == 1);
nA2 = sum(true_state == 0);

for k = 1:n_pts
    fpr_uni(k) = sum((flow_drop_pct >= thr_flow(k)) & (true_state == 0)) / nA2;
    tpr_uni(k) = sum((flow_drop_pct >= thr_flow(k)) & (true_state == 1)) / nA1;

    fpr_1h(k)  = sum((post_1h >= thr_prob(k)) & (true_state == 0)) / nA2;
    tpr_1h(k)  = sum((post_1h >= thr_prob(k)) & (true_state == 1)) / nA1;

    fpr_6h(k)  = sum((post_6h >= thr_prob(k)) & (true_state == 0)) / nA2;
    tpr_6h(k)  = sum((post_6h >= thr_prob(k)) & (true_state == 1)) / nA1;
end

auc_uni = trapz(fpr_uni, tpr_uni);
auc_1h  = trapz(fpr_1h,  tpr_1h);
auc_6h  = trapz(fpr_6h,  tpr_6h);

fpr_static10 = sum((flow_drop_pct >= 10) & (true_state == 0)) / nA2;
tpr_static10 = sum((flow_drop_pct >= 10) & (true_state == 1)) / nA1;

f2 = figure('Color','w','Units','pixels','Position',[120 100 900 580]);
plot(fpr_6h*100,  tpr_6h*100,  '-',  'Color', [0.05 0.45 0.80], 'LineWidth', 2.6); hold on;
plot(fpr_1h*100,  tpr_1h*100,  '--', 'Color', [0.90 0.50 0.05], 'LineWidth', 2.2);
plot(fpr_uni*100, tpr_uni*100, ':',  'Color', [0.45 0.45 0.45], 'LineWidth', 2.2);
plot(fpr_static10*100, tpr_static10*100, 'p', 'MarkerSize', 14, ...
     'MarkerFaceColor', [0.85 0.15 0.15], 'MarkerEdgeColor', 'k');
plot([0 100], [0 100], '-.k', 'LineWidth', 1.1);
grid on;
xlabel('False Positive Rate / False Alarm Rate — Type I Error (%)', 'FontSize', 11);
ylabel('True Positive Rate / Fault Detection Rate (%)', 'FontSize', 11);
title('Fig. 2: ROC Performance Comparison Across 50,000 Monte Carlo Scenarios (SE Aegean)', 'FontSize', 12);
legend(sprintf('Proposed 6-Hour AR(1) Recursive 3D Bayes (AUC = %.3f)', auc_6h), ...
       sprintf('Single-Step 1-Hour 3D Bayes (AUC = %.3f)', auc_1h), ...
       sprintf('Univariate Flow-Drop Detector (AUC = %.3f)', auc_uni), ...
       sprintf('Standard Coastal Static 10%% Alarm (FPR=%.1f%%, TPR=%.1f%%)', ...
               fpr_static10*100, tpr_static10*100), ...
       'Random Guess', 'Location', 'southeast', 'FontSize', 9.5);
xlim([0 100]); ylim([0 101]);
save_clean_fig(f2, 'Fig2_ROC_Comparison.png');

%% 5. STOCHASTIC RAYLEIGH DISPATCH COST & MULTI-BASIN SENSITIVITY
tau_grid = linspace(0.05, 0.95, 91);
n_basins = length(sigma_w_vec);

E_cost_basins   = zeros(n_basins, length(tau_grid));
C_FP_mean_basin = zeros(1, n_basins);
wow_mean_basin  = zeros(1, n_basins);
tau_star_th     = zeros(1, n_basins);
tau_star_mc     = zeros(1, n_basins);
min_cost_mc     = zeros(1, n_basins);
static_cost_mc  = zeros(1, n_basins);
cost_1h_mc      = zeros(1, n_basins);
fpr_opt_basin   = zeros(1, n_basins);
fnr_opt_basin   = zeros(1, n_basins);

for b = 1:n_basins
    sw = sigma_w_vec(b);

    C_FP_trial = zeros(N_MC, 1);
    wow_trial  = zeros(N_MC, 1);
    for i = 1:N_MC
        wow_d = 0; work_d = 0;
        while work_d < D_base && wow_d < max_wow
            Hs_day = sw * sqrt(-2 * log(max(rand, 1e-12)));
            if Hs_day <= Hs_lim
                work_d = work_d + 1;
            else
                wow_d = wow_d + 1;
            end
        end
        wow_trial(i)  = wow_d;
        C_FP_trial(i) = C_mob + (D_base + wow_d) * C_vessel;
    end

    C_FP_mean_basin(b) = mean(C_FP_trial);
    wow_mean_basin(b)  = mean(wow_trial);
    tau_star_th(b)     = C_FP_mean_basin(b) / (C_FP_mean_basin(b) + L_II);

    disp_s = (flow_drop_pct >= 10);
    static_cost_mc(b) = mean((disp_s & (true_state==0)) .* C_FP_trial + ...
                             (~disp_s & (true_state==1)) * L_II);

    disp_1h = (post_1h >= tau_star_th(b));
    cost_1h_mc(b) = mean((disp_1h & (true_state==0)) .* C_FP_trial + ...
                         (~disp_1h & (true_state==1)) * L_II);

    for k = 1:length(tau_grid)
        tau    = tau_grid(k);
        disp_b = (post_6h >= tau);
        E_cost_basins(b, k) = mean((disp_b & (true_state==0)) .* C_FP_trial + ...
                                   (~disp_b & (true_state==1)) * L_II);
    end

    [min_cost_mc(b), idx_min] = min(E_cost_basins(b, :));
    tau_star_mc(b) = tau_grid(idx_min);

    disp_opt = (post_6h >= tau_star_mc(b));
    fpr_opt_basin(b) = sum(disp_opt & (true_state == 0)) / nA2;
    fnr_opt_basin(b) = sum((~disp_opt) & (true_state == 1)) / nA1;
end

%% 6. FIGURE 3: TWO-PANEL AEGEAN COST REDUCTION & ZOOMED U-CURVE
f3 = figure('Color','w','Units','pixels','Position',[140 120 1160 510]);
subplot(1,2,1);
bar_vals = [static_cost_mc(idx_aegean), cost_1h_mc(idx_aegean), min_cost_mc(idx_aegean)] / 1000;
bh = bar(bar_vals, 0.48, 'FaceColor', 'flat');
bh.CData(1,:) = [0.82 0.22 0.22];
bh.CData(2,:) = [0.92 0.58 0.12];
bh.CData(3,:) = [0.08 0.48 0.80];
set(gca, 'XTick', 1:3, 'XTickLabel', ...
    {'Static 10%\newlineFlow Alarm', ...
     '1-h Single-Step\newline3D Bayes', ...
     '6-h AR(1)\newlineRecursive Bayes'}, ...
    'TickLabelInterpreter', 'tex', 'FontSize', 9.5);
xtickangle(0); xlim([0.4 3.6]);
ylabel('Expected Avoidable Cost per Anomaly (Thousand USD)', 'FontSize', 10.5);
title('Fig. 3A: Expected Cost Reduction (SE Aegean, 50,000 Runs)', 'FontSize', 11);
grid on; ylim([0 max(bar_vals)*1.18]);
for j = 1:3
    if j == 1
        lbl = sprintf('$%.1fk', bar_vals(j));
    else
        sav = (1 - bar_vals(j)/bar_vals(1)) * 100;
        lbl = sprintf('$%.1fk\n(-%.1f%%)', bar_vals(j), sav);
    end
    text(j, bar_vals(j) + max(bar_vals)*0.03, lbl, 'HorizontalAlignment', 'center', ...
         'VerticalAlignment', 'bottom', 'FontWeight', 'bold', 'FontSize', 9.5);
end

subplot(1,2,2);
plot(tau_grid*100, E_cost_basins(idx_aegean,:)/1000, '-', ...
     'Color', [0.05 0.45 0.80], 'LineWidth', 2.6); hold on;
plot(tau_star_mc(idx_aegean)*100, min_cost_mc(idx_aegean)/1000, 'o', ...
     'MarkerSize', 10, 'MarkerFaceColor', [0.15 0.68 0.22], 'MarkerEdgeColor', 'k');
xline(tau_star_th(idx_aegean)*100, '--', 'Color', [0.85 0.20 0.20], 'LineWidth', 1.7);
grid on;
xlabel('Bayesian Dispatch Decision Threshold \tau (%)', 'FontSize', 10.5);
ylabel('Expected Avoidable Cost per Anomaly (Thousand USD)', 'FontSize', 10.5);
title('Fig. 3B: Zoomed Cost Optimization U-Curve (SE Aegean)', 'FontSize', 11);
legend('6-Hour AR(1) Recursive Bayes Cost Curve', ...
       sprintf('Monte Carlo Minimum (\\tau^*_{MC} = %.0f%%, $%.2fk)', ...
               tau_star_mc(idx_aegean)*100, min_cost_mc(idx_aegean)/1000), ...
       sprintf('Theoretical Bayes Optimum (\\tau^*_{th} = %.1f%%)', ...
               tau_star_th(idx_aegean)*100), 'Location', 'north', 'FontSize', 9);
xlim([5 95]);
y_min3 = min(E_cost_basins(idx_aegean,:))/1000;
y_max3 = max(E_cost_basins(idx_aegean,:))/1000;
ylim([y_min3*0.85, y_max3*1.28]);
save_clean_fig(f3, 'Fig3_Cost_Optimization_Aegean.png');

%% 7. FIGURE 4: MULTI-BASIN RAYLEIGH WAVE & DYNAMIC THRESHOLD SENSITIVITY
Hs_axis    = linspace(0, 6.5, 400);
short_lbls = {'SoCal (Santa Monica)', 'SE Aegean (Primary)', 'North Sea (Norway)'};
cols       = [0.12 0.62 0.25; 0.05 0.45 0.80; 0.82 0.16 0.16];

f4 = figure('Color','w','Units','pixels','Position',[160 100 1180 520]);
subplot(1,2,1); hold on;
for b = 1:n_basins
    sw = sigma_w_vec(b);
    pdf_ray = (Hs_axis / sw^2) .* exp(-Hs_axis.^2 / (2 * sw^2));
    p_ex = exp(-Hs_lim^2 / (2 * sw^2)) * 100;
    plot(Hs_axis, pdf_ray, 'Color', cols(b,:), 'LineWidth', 2.4, ...
         'DisplayName', sprintf('%s (\\sigma_w=%.3fm, P>2m=%.1f%%)', ...
         short_lbls{b}, sw, p_ex));
end
xline(Hs_lim, '--k', 'LineWidth', 1.8, 'HandleVisibility', 'off');
text(2.12, 0.44, '\leftarrow DNV Crane Limit (H_s = 2.0 m)', ...
     'FontSize', 9.5, 'FontWeight', 'bold', 'Color', [0.15 0.15 0.15]);
grid on; xlabel('Significant Wave Height H_s (m)', 'FontSize', 10.5);
ylabel('Rayleigh Probability Density f(H_s)', 'FontSize', 10.5);
title('Fig. 4A: Regional Sea-State Distributions & WoW Risk', 'FontSize', 11.5);
legend('Location', 'northeast', 'FontSize', 8.8);
xlim([0 6.5]); ylim([0 0.88]);

subplot(1,2,2); hold on;
for b = 1:n_basins
    plot(tau_grid*100, E_cost_basins(b,:)/1000, 'Color', cols(b,:), 'LineWidth', 2.4, ...
         'DisplayName', sprintf('%s (\\tau^*_{MC}=%.0f%% | \\tau^*_{th}=%.1f%%, $%.2fk)', ...
         short_lbls{b}, tau_star_mc(b)*100, tau_star_th(b)*100, min_cost_mc(b)/1000));
    plot(tau_star_mc(b)*100, min_cost_mc(b)/1000, 'o', 'MarkerSize', 9.5, ...
         'MarkerFaceColor', cols(b,:), 'MarkerEdgeColor', 'k', ...
         'HandleVisibility', 'off');
end
grid on; xlabel('Bayesian Dispatch Decision Threshold \tau (%)', 'FontSize', 10.5);
ylabel('Expected Avoidable Cost per Anomaly (Thousand USD)', 'FontSize', 10.5);
title('Fig. 4B: Automatic Upward Shift of \tau^* in Rougher Seas', 'FontSize', 11.5);
legend('Location', 'northeast', 'FontSize', 8.5);
xlim([10 90]);
y_low4 = min(E_cost_basins(:, 6:86), [], 'all')/1000;
y_hi4  = max(E_cost_basins(:, 6:86), [], 'all')/1000;
ylim([y_low4*0.85, y_hi4*1.28]);
save_clean_fig(f4, 'Fig4_MultiBasin_Sensitivity.png');

%% 8. PRINT PUBLICATION-READY PERFORMANCE SUMMARY TABLE
fprintf('--- SIMULATION SUMMARY (N = %d Monte Carlo Scenarios, Exact AR(1)) ---\n', N_MC);
fprintf('Mean Weibull Prior P0(A1) across 0.5-5 yr lifecycle : %.2f%%\n', mean(priors_used)*100);
fprintf('AUC (Univariate Flow Alarm)                         : %.4f\n', auc_uni);
fprintf('AUC (Single-Step 1-Hour 3D Bayes)                   : %.4f\n', auc_1h);
fprintf('AUC (Proposed 6-Hour AR(1) Recursive 3D Bayes)      : %.4f\n', auc_6h);
fprintf('Static 10%% Flow Alarm (FPR / TPR)                   : %.2f%% / %.2f%%\n\n', ...
        fpr_static10*100, tpr_static10*100);

fprintf('%-34s | %6s | %6s | %7s | %6s | %6s | %7s | %6s | %5s | %6s\n', ...
        'Basin', 'sig_w', 'E[WoW]', 'E[C_FP]', 'tau_th', 'tau_MC', 'Static$', 'Bayes$', 'FPR%', 'Save%');
fprintf('%s\n', repmat('-', 1, 118));
for b = 1:n_basins
    save_pct = (1 - min_cost_mc(b) / static_cost_mc(b)) * 100;
    fprintf('%-34s | %5.3fm | %4.2fd | $%5.1fk | %5.1f%% | %5.1f%% | $%5.1fk | $%4.2fk | %4.2f%% | %5.2f%%\n', ...
            basin_names{b}, sigma_w_vec(b), wow_mean_basin(b), ...
            C_FP_mean_basin(b)/1000, tau_star_th(b)*100, tau_star_mc(b)*100, ...
            static_cost_mc(b)/1000, min_cost_mc(b)/1000, ...
            fpr_opt_basin(b)*100, save_pct);
end
fprintf('%s\n', repmat('-', 1, 118));
fprintf('All 4 publication-grade 300 DPI PNGs saved in current folder.\n');

%% LOCAL HELPER FUNCTION: HIGH-RES ASPECT-PRESERVING EXPORT (NO TOOLBAR)
function save_clean_fig(figHandle, filename)
    ax = findall(figHandle, 'Type', 'axes');
    for a = 1:numel(ax)
        try, ax(a).Toolbar.Visible = 'off'; catch, end
    end
    drawnow;
    if exist('exportgraphics', 'file')
        exportgraphics(figHandle, filename, 'Resolution', 300);
    else
        set(figHandle, 'PaperPositionMode', 'auto');
        print(figHandle, filename, '-dpng', '-r300');
    end
end
