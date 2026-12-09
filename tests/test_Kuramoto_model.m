%% Test 1: K=1
clear;
clc;
close all;

addpath('../src');

M = 20;

rng(0);

omega = 1 + 0.25*randn(M,1);
theta0 = (pi/2)*randn(M,1);
G = 1 + 0.25*randn(M);
K = 1;
fs = 500;
T = 10;

[t, theta, X, R] = Kuramoto_model(omega, theta0, G, K, fs, T);

disp(size(t));
disp(size(theta));
disp(size(X));
disp(size(R));

figure;
plot(t,R,'LineWidth',1.5);
xlabel('Time [s]');
ylabel('Kuramoto order parameter R');
title('Synchronization dynamics');
ylim([0 1]);
grid on;

[pce, eigenvalues, normalized_eigenvalues] = pc_entropy(X);

disp("Eigenvalues:");
disp(eigenvalues);

disp("Normalized eigenvalues:");
disp(normalized_eigenvalues);

disp("PC-entropy:");
disp(pce);

%% Test 2: let's vary K

clear;
clc;
close all;

addpath('../src');

M = 20;

rng(0);

omega = 1 + 0.25*randn(M,1);
theta0 = (pi/2)*randn(M,1);
G = 1 + 0.25*randn(M);
K_values = linspace(0,0.45,10);

fs = 1.25;
T = 819.2;
N = fs*T;

R_values = zeros(size(K_values));
pce_values = zeros(size(K_values));

transient_time = 0.5*T;

for i = 1:length(K_values)
    K = K_values(i);
    [t, theta, X, R] = Kuramoto_model(omega, theta0, G, K, fs, T);
    idx = t >= transient_time;
    R_values(i) = mean(R(idx));
    X_stable = X(idx,:);
    [pce, eigenvalues, normalized_eigenvalues] = pc_entropy(X_stable);
    pce_values(i) = pce;
end

figure;
plot(K_values, R_values, '-o', 'LineWidth', 1.5);
xlabel('Coupling strength K');
ylabel('Mean Kuramoto order parameter');
title('Synchronization as a function of K');
ylim([0 1]);
grid on;

figure;
plot(K_values, pce_values, '-o', 'LineWidth', 1.5);
xlabel('Coupling strength K');
ylabel('PC-entropy');
title('PC-entropy as a function of K');
ylim([0 1]);
grid on;

figure;
plot(R_values, pce_values, '-o', 'LineWidth', 1.5);
xlabel('Mean Kuramoto order parameter');
ylabel('PC-entropy');
title('PC-entropy as a function of synchronization');
ylim([0 1]);
grid on;

%% Test 3: check 50% stabilization

clear;
clc;
close all;

addpath('../src');

M = 20;

rng(0);

omega = 1 + 0.25*randn(M,1);
theta0 = (pi/2)*randn(M,1);
G = 1 + 0.25*randn(M);
K_values = linspace(0,0.45,10);

fs = 1.25;
T = 819.2;
N = fs*T;

R_values = zeros(size(K_values));
pce_values = zeros(size(K_values));
R_window_values = zeros(length(K_values),2);
pce_window_values = zeros(length(K_values),2);


for i = 1:length(K_values)
    K = K_values(i);
    [t, theta, X, R] = Kuramoto_model(omega, theta0, G, K, fs, T);
    idx_A = (t >= 0.5*T) & (t < 0.75*T);
    idx_B = (t >= 0.75*T);
    R_window_values(i,1) = mean(R(idx_A));
    R_window_values(i,2) = mean(R(idx_B));
    X_A = X(idx_A,:);
    pce_A = pc_entropy(X_A);
    pce_window_values(i,1) = pce_A;
    X_B = X(idx_B,:);
    pce_B = pc_entropy(X_B);
    pce_window_values(i,2) = pce_B;
    idx = t >= 0.5*T;
    R_values(i) = mean(R(idx));
    X_stable = X(idx,:);
    pce_values(i) = pc_entropy(X_stable);

end

delta_R = abs(R_window_values(:,1) - R_window_values(:,2));
delta_pce = abs(pce_window_values(:,1) - pce_window_values(:,2));

figure;
plot(K_values, delta_R, '-o', 'LineWidth', 1.5);
xlabel('Coupling strength K');
ylabel('Absolute difference in R');
title('Stability analysis of Kuramoto order parameter');
grid on;

figure;
plot(K_values, delta_pce, '-o', 'LineWidth', 1.5);
xlabel('Coupling strength K');
ylabel('Absolute difference in PC-entropy');
title('Stability analysis of PC-entropy');
grid on;

%% Test 4: temporal evolution of R for some representative K values

clear;
clc;
close all;

addpath('../src');

M = 20;

rng(0);

omega = 1 + 0.25*randn(M,1);
theta0 = (pi/2)*randn(M,1);
G = 1 + 0.25*randn(M);

K_test = [0, 0.20, 0.45];

fs = 1.25;
T = 819.2;

figure;
hold on;

for i = 1:length(K_test)
    K = K_test(i);
    [t, theta, X, R] = Kuramoto_model(omega, theta0, G, K, fs, T);
    plot(t, R, 'LineWidth', 1.3);

end

xline(0.5*T, '--k', 'Start window A');
xline(0.75*T, '--r', 'Start window B');
xlabel('Time [s]');
ylabel('Kuramoto order parameter R');
title('Kuramoto synchronization dynamics for different K');
legend('K = 0', 'K = 0.20', 'K = 0.45', 'Location', 'best');
ylim([0 1]);
grid on;
hold off;


%% Test 5: Comparison of R fluctuations between windows

clear;
clc;
close all;

addpath('../src');

M = 20;

rng(0);

omega = 1 + 0.25*randn(M,1);
theta0 = (pi/2)*randn(M,1);
G = 1 + 0.25*randn(M);

K_values = linspace(0,0.45,10);

fs = 1.25;
T = 819.2;
N = fs*T;

R_mean_values = zeros(length(K_values),2);
R_std_values = zeros(length(K_values),2);

for i = 1:length(K_values)
    K = K_values(i);
    [t, theta, X, R] = Kuramoto_model(omega, theta0, G, K, fs, T);

    idx_A = (t >= 0.5*T) & (t < 0.75*T);
    idx_B = (t >= 0.75*T);

    R_mean_values(i,1) = mean(R(idx_A));
    R_mean_values(i,2) = mean(R(idx_B));

    R_std_values(i,1) = std(R(idx_A));
    R_std_values(i,2) = std(R(idx_B));

end

delta_R_mean = abs(R_mean_values(:,1) - R_mean_values(:,2));
delta_R_std = abs(R_std_values(:,1) - R_std_values(:,2));

disp("Mean R in window A and B:");
disp(R_mean_values);

disp("Standard deviation of R in window A and B:");
disp(R_std_values);

disp("Difference in standard deviation:");
disp(delta_R_std);

disp("Difference in mean:");
disp(delta_R_mean);

figure;
plot(K_values, delta_R_std, '-o', 'LineWidth', 1.5);
hold on
plot(K_values, delta_R_mean, '-o', 'LineWidth', 1.5);
legend('Difference in std of R', 'Difference in mean of R');
xlabel('Coupling strength K');
ylabel('Difference');
title('Comparison of R fluctuations between windows');
grid on;

%% Test 6A: Numerical robustness

clear;
clc;
close all;

addpath('../src');

rng(0);

M = 20;
K_test = [0, 0.20, 0.45];

fs = 1.25;
T = 819.2;
N = fs*T;
transient_time = 0.5*T;

omega = 1 + 0.25*randn(M,1);
theta0 = (pi/2)*randn(M,1);
G = 1 + 0.25*randn(M);

options_default = odeset();
options_medium = odeset('RelTol', 1e-6, 'AbsTol', 1e-9);
options_high = odeset('RelTol', 1e-8, 'AbsTol', 1e-11);

options_list = {options_default, options_medium, options_high};

R_tolerance_values = zeros(length(options_list),length(K_test));
pce_tolerance_values = zeros(length(options_list),length(K_test));

for j = 1:length(options_list)
    options = options_list{j};
    for i = 1:length(K_test)
        K = K_test(i);
        [t, theta, X, R] = Kuramoto_model(omega, theta0, G, K, fs, T, options);
        idx = t >= transient_time;
        R_tolerance_values(j,i) = mean(R(idx));
        X_stable = X(idx,:);
        pce_tolerance_values(j,i) = pc_entropy(X_stable);
    end
end

delta_R_default = abs(R_tolerance_values(1,:)-R_tolerance_values(3,:));
delta_R_medium = abs(R_tolerance_values(2,:)-R_tolerance_values(3,:));

delta_pce_default = abs(pce_tolerance_values(1,:)-pce_tolerance_values(3,:));
delta_pce_medium = abs(pce_tolerance_values(2,:)-pce_tolerance_values(3,:));

format long g;

disp("Absolute differences in R:");
disp(delta_R_default);
disp(delta_R_medium);

disp("Absolute differences in PC-entropy:");
disp(delta_pce_default);
disp(delta_pce_medium);

disp("Mean R for different numerical tolerances:");
disp(R_tolerance_values);

disp("PC-entropy for different numerical tolerances:");
disp(pce_tolerance_values);

format short;

%% Test 6b: Statistical robustness

clear;
clc;
close all;

addpath('../src');

rng(0);

M = 20;
Q = 50;
K_values = linspace(0,0.45,10);

fs = 1.25;
T = 819.2;
N = fs*T;
transient_time = 0.5*T;

R_values = zeros(Q,length(K_values));
pce_values = zeros(Q,length(K_values));

options = odeset('RelTol', 1e-6, 'AbsTol', 1e-9);

for r = 1:Q
    omega = 1 + 0.25*randn(M,1);
    theta0 = (pi/2)*randn(M,1);
    G = 1 + 0.25*randn(M);

    for i = 1:length(K_values)
        K = K_values(i);
        [t, theta, X, R] = Kuramoto_model(omega, theta0, G, K, fs, T, options);
        idx = t >= transient_time;
        R_values(r,i) = mean(R(idx));
        X_stable = X(idx,:);
        [pce, eigenvalues, normalized_eigenvalues] = pc_entropy(X_stable);
        pce_values(r,i) = pce;
    end
end

R_mean = mean(R_values);
pce_mean = mean(pce_values);

R_std = std(R_values);
pce_std = std(pce_values);

R_sem = R_std./sqrt(size(R_values,1));
pce_sem = pce_std./sqrt(size(pce_values,1));

figure;
errorbar(K_values, R_mean, R_sem, '-o', 'LineWidth', 1.5);
xlabel('Coupling strength K');
ylabel('Mean Kuramoto order parameter');
title('Synchronization as a function of K (mean ± SEM)');
ylim([0 1]);
grid on;

figure;
errorbar(K_values, pce_mean, pce_sem, '-o', 'LineWidth', 1.5);
xlabel('Coupling strength K');
ylabel('Mean PC-entropy');
title('PC-entropy as a function of K (mean ± SEM)');
ylim([0 1]);
grid on;

figure;
errorbar(R_mean, pce_mean, pce_sem, pce_sem, ...
    R_sem, R_sem, '-o', 'LineWidth', 1.5);
xlabel('Mean Kuramoto order parameter');
ylabel('Mean PC-entropy');
title('PC-entropy as a function of synchronization (mean ± SEM)');
xlim([0 1]);
ylim([0 1]);
grid on;

pearson_mean = corr(R_mean(:), pce_mean(:), 'Type', 'Pearson');
fprintf('Pearson correlation between means: %.6f\n', pearson_mean);

spearman_mean = corr(R_mean(:), pce_mean(:), 'Type', 'Spearman');
fprintf('Spearman correlation between means: %.6f\n', spearman_mean);


pearson_values = nan(Q,1);
spearman_values = nan(Q,1);

for r = 1:Q

    R_r = R_values(r,:);
    pce_r = pce_values(r,:);

    pearson_values(r) = corr(R_r(:), pce_r(:), 'Type', 'Pearson');
    spearman_values(r) = corr(R_r(:), pce_r(:), 'Type', 'Spearman');

end

pearson_avg = mean(pearson_values,'omitnan');
pearson_std = std(pearson_values,'omitnan');
pearson_median = median(pearson_values,'omitnan');
pearson_min = min(pearson_values,[],'omitnan');
pearson_max = max(pearson_values,[],'omitnan');
spearman_avg = mean(spearman_values,'omitnan');
spearman_std = std(spearman_values,'omitnan');
spearman_median = median(spearman_values,'omitnan');
spearman_min = min(spearman_values,[],'omitnan');
spearman_max = max(spearman_values,[],'omitnan');

pearson_valid = sum(isfinite(pearson_values));
spearman_valid = sum(isfinite(spearman_values));

figure;
histogram(pearson_values, 'BinWidth', 0.05);
hold on;
xline(pearson_avg, '--r', 'Mean', 'LineWidth', 1.5);
xlabel('Pearson correlation coefficient');
ylabel('Number of realizations');
title('Distribution of Pearson correlations');
xlim([-1 1]);
grid on;
hold off;

figure;
histogram(spearman_values, 'BinWidth', 0.05);
hold on;
xline(spearman_avg, '--r', 'Mean', 'LineWidth', 1.5);
xlabel('Spearman correlation coefficient');
ylabel('Number of realizations');
title('Distribution of Spearman correlations');
xlim([-1 1]);
grid on;
hold off;


coefficients = polyfit(R_mean, pce_mean, 1);

slope = coefficients(1);
intercept = coefficients(2);

pce_predicted = polyval(coefficients, R_mean);

SS_res = sum((pce_mean - pce_predicted).^2);
SS_tot = sum((pce_mean - mean(pce_mean)).^2);

R_squared = 1 - SS_res/SS_tot;

RMSE = sqrt(mean((pce_mean - pce_predicted).^2));

R_fit = linspace(min(R_mean), max(R_mean), 100);
pce_fit = polyval(coefficients, R_fit);

figure;
hold on;
errorbar(R_mean, pce_mean, pce_sem, pce_sem, R_sem, R_sem, 'o', 'LineWidth', 1.5);
plot(R_fit, pce_fit, '--r', 'LineWidth', 1.5);
xlabel('Mean Kuramoto order parameter');
ylabel('Mean PC-entropy');
title(sprintf('Linear regression (R^2 = %.4f)', R_squared));
legend('Experimental mean ± SEM', 'Linear fit', 'Location', 'best');
xlim([0 1]);
ylim([0 1]);
grid on;
hold off;