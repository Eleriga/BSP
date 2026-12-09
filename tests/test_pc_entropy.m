
%% Test 1: 4 identical channels

clear;
clc;
close all;

addpath('../src');

fs = 500;       % Sampling frequency
T = 5;          % Signal duration 
f = 10;         % Signal frequency

N = fs*T;
t = linspace(0, T-1/fs, N);

x = sin(2*pi*f*t);

X = [x(:),x(:),x(:),x(:)];

[pce, eigenvalues, normalized_eigenvalues] = pc_entropy(X);

disp("Eigenvalues:");
disp(eigenvalues);

disp("Normalized eigenvalues:");
disp(normalized_eigenvalues);

disp("PC-entropy:");
disp(pce);

figure;
plot(t, X);
xlabel("Time [s]");
ylabel("Amplitude");
title("Four identical channels");
legend("Channel 1", "Channel 2", "Channel 3", "Channel 4");
grid on;

%% Save results Test 1

resultsFolder = '../results/test1_identical_channels';

if ~exist(resultsFolder,'dir')
    mkdir(resultsFolder);
end

save(fullfile(resultsFolder,'results_test1.mat'), ...
    'X','t','fs','T','f','pce','eigenvalues','normalized_eigenvalues');

saveas(gcf, fullfile(resultsFolder,'signals_test1.png'));

%% Test 2: 4 independent Gaussian channels

clear;
clc;
close all;

addpath('../src');

fs = 500;       
T = 5;        

N = fs*T;
t = linspace(0, T-1/fs, N);

rng(0);
X = randn(N,4);

[pce, eigenvalues, normalized_eigenvalues] = pc_entropy(X);

disp("Eigenvalues:");
disp(eigenvalues);

disp("Normalized eigenvalues:");
disp(normalized_eigenvalues);

disp("PC-entropy:");
disp(pce);

figure;
plot(t, X);
xlabel("Time [s]");
ylabel("Amplitude");
title("Four independent Gaussian channels");
legend("Channel 1", "Channel 2", "Channel 3", "Channel 4");
grid on;

%% Save results Test 2

resultsFolder = '../results/test2_independent_Gaussian_channels';

if ~exist(resultsFolder,'dir')
    mkdir(resultsFolder);
end

save(fullfile(resultsFolder,'results_test2.mat'), ...
    'X','t','fs','T','pce','eigenvalues','normalized_eigenvalues');

saveas(gcf, fullfile(resultsFolder,'signals_test2.png'));

%% Test 3: 4 sinusoidal signals with different phases

clear;
clc;
close all;

addpath('../src');

fs = 500;       
T = 5;  
f = 10;

N = fs*T;
t = linspace(0, T-1/fs, N);

x1 = sin(2*pi*f*t);
x2 = sin(2*pi*f*t + pi/2);
x3 = sin(2*pi*f*t + pi);
x4 = sin(2*pi*f*t + 3*pi/2);

X = [x1(:),x2(:),x3(:),x4(:)];

[pce, eigenvalues, normalized_eigenvalues] = pc_entropy(X);

disp("Eigenvalues:");
disp(eigenvalues);

disp("Normalized eigenvalues:");
disp(normalized_eigenvalues);

disp("PC-entropy:");
disp(pce);

% 5. Plot signals
figure;
plot(t, X);
xlabel("Time [s]");
ylabel("Amplitude");
title("Four sinusoidal channels with different phases");
legend("Channel 1", "Channel 2", "Channel 3", "Channel 4");
grid on;

%% Save results Test 3

resultsFolder = '../results/test3_phase_shifted_channels';

if ~exist(resultsFolder,'dir')
    mkdir(resultsFolder);
end

save(fullfile(resultsFolder,'results_test3.mat'), ...
    'X','t','fs','T','f','pce','eigenvalues','normalized_eigenvalues');

saveas(gcf, fullfile(resultsFolder,'signals_test3.png'));


%% Test 4: 4 independent Gaussian channels with different variances

clear;
clc;
close all;

addpath('../src');

fs = 500;
T = 5;

N = fs*T;
t = linspace(0, T-1/fs, N);

rng(0);
variances = [1,2,3,4];

X = randn(N,4).*sqrt(variances);

[pce, eigenvalues, normalized_eigenvalues] = pc_entropy(X);

disp("Eigenvalues:");
disp(eigenvalues);

disp("Normalized eigenvalues:");
disp(normalized_eigenvalues);

disp("PC-entropy:");
disp(pce);

figure;
plot(t, X);
xlabel("Time [s]");
ylabel("Amplitude");
title("Independent Gaussian channels with different variances");
legend("Channel 1", "Channel 2", "Channel 3", "Channel 4");
grid on;

%% Save results Test 4

resultsFolder = '../results/test4_different_variances';

if ~exist(resultsFolder,'dir')
    mkdir(resultsFolder);
end

save(fullfile(resultsFolder,'results_test4.mat'), ...
    'X','t','fs','T','variances','pce','eigenvalues','normalized_eigenvalues');

saveas(gcf, fullfile(resultsFolder,'signals_test4.png'));


%% Test 5: 4 correlated Gaussian channels with independent noise

clear;
clc;
close all;

addpath('../src');

fs = 500;
T = 5;

N = fs*T;
t = linspace(0, T-1/fs, N);

rng(0);

common_variance = 1;
noise_variance = 0.5;

common_signal = randn(N,1).*sqrt(common_variance);

noise = randn(N,4).*sqrt(noise_variance);

X = repmat(common_signal,1,4)+noise;

[pce, eigenvalues, normalized_eigenvalues] = pc_entropy(X);

disp("Eigenvalues:");
disp(eigenvalues);

disp("Normalized eigenvalues:");
disp(normalized_eigenvalues);

disp("PC-entropy:");
disp(pce);

figure;
plot(t, X);
xlabel("Time [s]");
ylabel("Amplitude");
title("Correlated Gaussian channels with independent noise");
legend("Channel 1", "Channel 2", "Channel 3", "Channel 4");
grid on;

%% Save results Test 5

resultsFolder = '../results/test5_correlated_channels';

if ~exist(resultsFolder,'dir')
    mkdir(resultsFolder);
end

save(fullfile(resultsFolder,'results_test5.mat'), ...
    'X','t','fs','T','common_variance','noise_variance', ...
    'pce','eigenvalues','normalized_eigenvalues');

saveas(gcf, fullfile(resultsFolder,'signals_test5.png'));


%% Test 6: PC-entropy as a function of noise variance

clear;
clc;
close all;

addpath('../src');

fs = 500;
T = 5;
N = fs*T;

M = 4;

rng(0);
common_variance = 1;
noise_variances = [0, 0.1, 0.5, 1, 2, 5, 10];

common_signal = randn(N,1).*sqrt(common_variance);

base_noise = randn(N,4);

pce_values = zeros(size(noise_variances));

for i = 1:length(noise_variances)

    noise_variance = noise_variances(i);
    noise = base_noise*sqrt(noise_variance);
    X = repmat(common_signal,1,4)+noise;
    pce_values(i) = pc_entropy(X);

end

disp("Noise variances:");
disp(noise_variances);

disp("PC-entropy values:");
disp(pce_values);

figure;
plot(noise_variances, pce_values, '-o', 'LineWidth', 1.5);
xlabel("Noise variance");
ylabel("PC-entropy");
title("PC-entropy as a function of noise variance");
ylim([0 1]);
grid on;

%% Save results Test 6

resultsFolder = '../results/test6_noise_variance_analysis';

if ~exist(resultsFolder,'dir')
    mkdir(resultsFolder);
end

save(fullfile(resultsFolder,'results_test6.mat'), ...
    'fs','T','N','M','common_variance','noise_variances', ...
    'common_signal','base_noise','pce_values');

saveas(gcf, fullfile(resultsFolder,'noise_variance_test6.png'));
