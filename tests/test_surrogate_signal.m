%% Test 1: Basic properties of surrogate signals

clear;
clc;
close all;

addpath('../src');

rng(0);

N = 1024;
M = 4;
fs = 100;

t = (0:N-1)'/fs;
X = randn(N,M);
X_surrogate = surrogate_signal(X);

disp("Size of surrogate signl:");
disp(size(X_surrogate));
disp("The nature of surrogate signal is real?");
disp(isreal(X_surrogate));

X_mean = mean(X);
X_surrogate_mean = mean(X_surrogate);
X_var = var(X);
X_surrogate_var = var(X_surrogate);

disp("Difference between X mena and X_surrogate mean:");
disp(abs(X_mean-X_surrogate_mean));
disp("Difference between the variance of X and the variance of X_surrogate:");
disp(abs(X_var-X_surrogate_var));

disp("Are original and surrogate signals identical?");
disp(isequal(X, X_surrogate));

figure;

subplot(2,1,1);
plot(t, X(:,1));
title('Original signal - Channel 1');
xlabel('Time [s]');
ylabel('Amplitude');
grid on;

subplot(2,1,2);
plot(t, X_surrogate(:,1));
title('Surrogate signal - Channel 1');
xlabel('Time [s]');
ylabel('Amplitude');
grid on;

%% Test 2: Power spectrum preservation

clear;
clc;
close all;

addpath('../src');

rng(0);

N_values = [1024, 1025];
M = 4;

for i = 1:length(N_values)
    N = N_values(i);
    X = randn(N,M);
    X_surrogate = surrogate_signal(X);

    F = fft(X);
    F_surrogate = fft(X_surrogate);
    
    P = 1/N*(abs(F).^2);
    P_surrogate = 1/N*(abs(F_surrogate).^2);


    fprintf("The maximum error between the power spectrum, with %d samples is:", N);
    disp(max(abs(P-P_surrogate), [], 'all')); 

end

%% Test 3: Independent phase randomization

clear;
clc;
close all;

addpath('../src');

rng(0);

N = 1024;
M = 4;
fs = 100;

t = (0:N-1)'/fs;
x = randn(N,1);
X = repmat(x,1,M);
X_surrogate = surrogate_signal(X);

R = corrcoef(X);
R_surrogate = corrcoef(X_surrogate);

disp("Correlation matrix of original signals:")
disp(R);
disp("Correlation matrix of surrogate signals:")
disp(R_surrogate);

%% Test 4: Null distribution of PC-entropy

clear;
clc;
close all;

addpath('../src');

rng(0);

N = 1024;
M = 4;
Q = 1000;

x = randn(N,1);
X = repmat(x,1,M);

pce = pc_entropy(X);
pce_null = pce_null_distribution(X,Q);

null_distribution_mean = mean(pce_null);
null_distribution_std = std(pce_null);

disp("Mean of null distribution:");
disp(null_distribution_mean);

disp("Standard deviation of null distribution:");
disp(null_distribution_std);

disp("Original PC-Entropy:");
disp(pce);

disp("Minimum PC-Entropy of null distribution:");
disp(min(pce_null));

disp("Maximum PC-Entropy of null distribution:");
disp(max(pce_null));

figure;
histogram(pce_null, 50);
hold on;
xline(pce, 'r', 'LineWidth', 2);
xline(null_distribution_mean, '--k', 'LineWidth', 2);
title("PC-Entropy Null Distribution");
xlabel("PC-Entropy");
ylabel("Frequency");
legend("Null distribution", "Original PCE", "Null mean");
xlim([0 1]);
grid on;
hold off;


%% Test 5A: Statistical significance with identical signals

clear;
clc;
close all;

addpath('../src');

rng(0);

N = 1024;
M = 4;
Q = 1000;
alpha = 0.05;

x = randn(N,1);
X = repmat(x,1,M);

pce = pc_entropy(X);
pce_null = pce_null_distribution(X,Q);

null_distribution_mean = mean(pce_null);
null_distribution_std = std(pce_null);

[threshold, z_score, p_value, is_significant_threshold, is_significant_pvalue] = pce_significance(pce, pce_null, alpha);

disp("Original PCE:");
disp(pce);

disp("Null distribution mean:");
disp(null_distribution_mean);

disp("Null distribution standard deviation:");
disp(null_distribution_std);

disp("Threshold:");
disp(threshold);

disp("Z score:");
disp(z_score);

disp("p value:");
disp(p_value);

disp("Is the PCE significant according to the threshold?");
disp(is_significant_threshold);

disp("Is the PCE significant according to the p-value?");
disp(is_significant_pvalue);

figure;
histogram(pce_null, 50);
hold on;

xline(pce, 'r', 'LineWidth', 2);
xline(null_distribution_mean, '--k', 'LineWidth', 2);
xline(threshold, ':b', 'LineWidth', 2);

title("PC-Entropy Null Distribution");
xlabel("PC-Entropy");
ylabel("Frequency");

legend("Null distribution", "Original PCE", ...
    "Null mean", "Threshold");

xlim([0 1]);
grid on;
hold off;


%% Test 5B: Statistical significance with independent signals with the same variance

clear;
clc;
close all;

addpath('../src');

rng(0);

N = 1024;
M = 4;
Q = 1000;
alpha = 0.05;

X = randn(N,M);

pce = pc_entropy(X);
pce_null = pce_null_distribution(X,Q);
null_distribution_mean = mean(pce_null);

[threshold, z_score, p_value, is_significant_threshold, is_significant_pvalue] = pce_significance(pce, pce_null, alpha);

disp("Threshold:");
disp(threshold);

disp("Z score:");
disp(z_score);

disp("p value:");
disp(p_value);

disp("Is the PCE significant according to the threshold?");
disp(is_significant_threshold);

disp("Is the PCE significant according to the p-value?");
disp(is_significant_pvalue);

figure;
histogram(pce_null, 50);
hold on;
xline(pce, 'r', 'LineWidth', 2);
xline(null_distribution_mean, '--k', 'LineWidth', 2);
xline(threshold, ':b', 'LineWidth', 2);
title("PC-Entropy Null Distribution");
xlabel("PC-Entropy");
ylabel("Frequency");
legend("Null distribution", "Original PCE", "Null mean", "Threshold");
xlim([0 1]);
grid on;
hold off;

%% Test 5C: Statistical significance with independent signals with different variances

clear;
clc;
close all;

addpath('../src');

rng(0);

N = 1024;
M = 4;
Q = 1000;
alpha = 0.05;

variances = [1,4,25,100];
X = randn(N,M).*sqrt(variances);

pce = pc_entropy(X);
pce_null = pce_null_distribution(X,Q);
null_distribution_mean = mean(pce_null);

[threshold, z_score, p_value, is_significant_threshold, is_significant_pvalue] = pce_significance(pce, pce_null, alpha);

disp("Original PCE:");
disp(pce);

disp("Null distribution mean:");
disp(null_distribution_mean);

disp("Threshold:");
disp(threshold);

disp("Z score:");
disp(z_score);

disp("p value:");
disp(p_value);

disp("Is the PCE significant according to the threshold?");
disp(is_significant_threshold);

disp("Is the PCE significant according to the p-value?");
disp(is_significant_pvalue);

figure;
histogram(pce_null, 50);
hold on;
xline(pce, 'r', 'LineWidth', 2);
xline(null_distribution_mean, '--k', 'LineWidth', 2);
xline(threshold, ':b', 'LineWidth', 2);
title("PC-Entropy Null Distribution");
xlabel("PC-Entropy");
ylabel("Frequency");
legend("Null distribution", "Original PCE", "Null mean", "Threshold");
xlim([0 1]);
grid on;
hold off;


