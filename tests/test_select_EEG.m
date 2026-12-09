%% Test 1: Selected signal dimensions

clear;
clc;
close all;

addpath('../src');

dataset_path = '../data/eegmat.0';

rest_file = fullfile(dataset_path, 'Subject00_1.edf');
task_file = fullfile(dataset_path, 'Subject00_2.edf');

[X_rest, fs_rest, channel_labels_rest] = load_EEG(rest_file);
[X_task, fs_task, channel_labels_task] = load_EEG(task_file);

global_channels = ["EEG Fp1", "EEG Fp2", "EEG F3",  "EEG F4", ...
    "EEG F7",  "EEG F8", "EEG T3",  "EEG T4", "EEG C3",  "EEG C4", ...
    "EEG T5",  "EEG T6", "EEG P3",  "EEG P4", "EEG O1",  "EEG O2", ...
    "EEG Fz",  "EEG Cz", "EEG Pz"];

frontal_channels = ["EEG Fp1", "EEG Fp2", "EEG F7",  "EEG F3", ...
    "EEG Fz",  "EEG F4", "EEG F8"];

T = 60;

X_rest_global = select_EEG(X_rest, fs_rest, channel_labels_rest, global_channels, T);
X_task_global = select_EEG(X_task, fs_task, channel_labels_task, global_channels, T);
X_rest_frontal = select_EEG(X_rest, fs_rest, channel_labels_rest, frontal_channels, T);
X_task_frontal = select_EEG(X_task, fs_task, channel_labels_task, frontal_channels, T);

disp("Rest global matrix dimensions:");
disp(size(X_rest_global));

disp("Task global matrix dimensions:");
disp(size(X_task_global));

disp("Rest frontal matrix dimensions:");
disp(size(X_rest_frontal));

disp("Task frontal matrix dimensions:");
disp(size(X_task_frontal));


%% Test 2: Selection integrity

clear;
clc;
close all;

addpath('../src');

dataset_path = '../data/eegmat.0';

rest_file = fullfile(dataset_path, 'Subject00_1.edf');
task_file = fullfile(dataset_path, 'Subject00_2.edf');

[X_rest, fs_rest, channel_labels_rest] = load_EEG(rest_file);
[X_task, fs_task, channel_labels_task] = load_EEG(task_file);

global_channels = ["EEG Fp1", "EEG Fp2", "EEG F3",  "EEG F4", ...
    "EEG F7",  "EEG F8", "EEG T3",  "EEG T4", "EEG C3",  "EEG C4", ...
    "EEG T5",  "EEG T6", "EEG P3",  "EEG P4", "EEG O1",  "EEG O2", ...
    "EEG Fz",  "EEG Cz", "EEG Pz"];

frontal_channels = ["EEG Fp1", "EEG Fp2", "EEG F7",  "EEG F3", ...
    "EEG Fz",  "EEG F4", "EEG F8"];

T = 60;

X_rest_global = select_EEG(X_rest, fs_rest, channel_labels_rest, global_channels, T);
X_task_global = select_EEG(X_task, fs_task, channel_labels_task, global_channels, T);
X_rest_frontal = select_EEG(X_rest, fs_rest, channel_labels_rest, frontal_channels, T);
X_task_frontal = select_EEG(X_task, fs_task, channel_labels_task, frontal_channels, T);

N_rest = T * fs_rest;
N_task = T * fs_task;

X_rest_global_expected = X_rest(1:N_rest,1:19);
X_task_global_expected = X_task(1:N_task,1:19);

frontal_idx = [1, 2, 5, 3, 17, 4, 6];
X_rest_frontal_expected = X_rest(1:N_rest,frontal_idx);
X_task_frontal_expected = X_task(1:N_task,frontal_idx);

disp("Rest global selection integrity:");
disp(isequal(X_rest_global, X_rest_global_expected));

disp("Task global selection integrity:");
disp(isequal(X_task_global, X_task_global_expected));

disp("Rest frontal selection integrity:");
disp(isequal(X_rest_frontal, X_rest_frontal_expected));

disp("Task frontal selection integrity:");
disp(isequal(X_task_frontal, X_task_frontal_expected));
