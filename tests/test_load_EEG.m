%% Test 1: Output validation

clear;
clc;
close all;

addpath('../src');

dataset_path = '../data/eegmat.0';

rest_file = fullfile(dataset_path, 'Subject00_1.edf');
task_file = fullfile(dataset_path, 'Subject00_2.edf');

[X_rest, fs_rest, channel_labels_rest] = load_EEG(rest_file);
[X_task, fs_task, channel_labels_task] = load_EEG(task_file);

disp("Rest signal matrix dimension:")
disp(size(X_rest));
disp("Task signal matrix dimension:")
disp(size(X_task));

disp("Rest sampling frequency:")
disp(fs_rest);
disp("Task sampling frequency:")
disp(fs_task);

disp("Rest channel labels:")
disp(channel_labels_rest);
disp("Task channel labels:")
disp(channel_labels_task);
disp("Matching channel labels:");
disp(isequal(channel_labels_rest, channel_labels_task));

%% Test 2: EEG signal visualization

clear;
clc;
close all;

addpath('../src');

dataset_path = '../data/eegmat.0';

filename = fullfile(dataset_path, 'Subject00_1.edf');

[X, fs, channel_labels] = load_EEG(filename);

N = size(X,1);
t = (0:N-1)' / fs;
T_plot = 10;
idx = t < T_plot;

selected_channels = ["EEG Fp1", "EEG Fp2", "EEG O1", "EEG O2"];

figure;
for i = 1:length(selected_channels)
    channel_idx = find(channel_labels == selected_channels(i));
    subplot(4,1,i);
    plot(t(idx), X(idx,channel_idx));
    title(selected_channels(i));
    xlabel('Time (s)');
    ylabel('Amplitude (\muV)');
    xlim([0 T_plot]);
    grid on;
end
sgtitle('Subject 00 - Rest condition');
