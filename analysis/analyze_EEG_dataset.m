%% PCE analysis of the entire EEG dataset

clear; 
clc; 
close all;

addpath('../src');

dataset_path = '../data/eegmat.0';

global_channels = ["EEG Fp1", "EEG Fp2", "EEG F3", "EEG F4", "EEG F7", "EEG F8", ...
    "EEG T3", "EEG T4", "EEG C3", "EEG C4", "EEG T5", "EEG T6", "EEG P3", "EEG P4", ...
    "EEG O1", "EEG O2", "EEG Fz", "EEG Cz", "EEG Pz"];

frontal_channels = ["EEG Fp1", "EEG Fp2", "EEG F7", "EEG F3", "EEG Fz", "EEG F4", "EEG F8"];

T = 60;
T_segment = 10;

number_subjects = 36;
number_bands = 5;
number_segments = T/T_segment;

subject_ids = 0:number_subjects-1;

PCE_global_rest = NaN(number_subjects,number_bands);
PCE_global_task = NaN(number_subjects,number_bands);

PCE_frontal_rest = NaN(number_subjects,number_bands);
PCE_frontal_task = NaN(number_subjects,number_bands);

PCE_segments_global_rest = NaN(number_subjects, number_segments,number_bands);
PCE_segments_global_task = NaN(number_subjects, number_segments,number_bands);

PCE_segments_frontal_rest = NaN(number_subjects, number_segments,number_bands);
PCE_segments_frontal_task = NaN(number_subjects, number_segments,number_bands);

tic;

for i = 1:number_subjects

    subject_id = subject_ids(i);
    filename_rest = fullfile(dataset_path, sprintf('Subject%02d_1.edf',subject_id));
    filename_task = fullfile(dataset_path, sprintf('Subject%02d_2.edf',subject_id));

    [pce_segments, pce_mean, band_names] = compute_EEG_pce(filename_rest, global_channels,T,T_segment);
    PCE_global_rest(i,:) = pce_mean;
    PCE_segments_global_rest(i,:,:) = reshape(pce_segments,[1,number_segments,number_bands]);
    
    [pce_segments, pce_mean, ~] = compute_EEG_pce(filename_task, global_channels,T,T_segment);
    PCE_global_task(i,:) = pce_mean;
    PCE_segments_global_task(i,:,:) = reshape(pce_segments,[1,number_segments,number_bands]);

    [pce_segments, pce_mean, ~] = compute_EEG_pce(filename_rest, frontal_channels,T,T_segment);
    PCE_frontal_rest(i,:) = pce_mean;
    PCE_segments_frontal_rest(i,:,:) = reshape(pce_segments,[1,number_segments,number_bands]);

    [pce_segments, pce_mean, ~] = compute_EEG_pce(filename_task, frontal_channels,T,T_segment);
    PCE_frontal_task(i,:) = pce_mean;
    PCE_segments_frontal_task(i,:,:) = reshape(pce_segments,[1,number_segments,number_bands]);
end

elab_time = toc;

fprintf('Total execution time: %.2f seconds.\n',elab_time);

%% Validation of dataset analysis

mean_matrices = {PCE_global_rest, PCE_global_task, PCE_frontal_rest, PCE_frontal_task};
segment_matrices = {PCE_segments_global_rest, PCE_segments_global_task, PCE_segments_frontal_rest, PCE_segments_frontal_task};
configuration_names = ["Global - Rest", "Global - Task", "Frontal - Rest", "Frontal - Task"];

tol = 1e-12;

for i = 1:length(mean_matrices)

    PCE_mean = mean_matrices{i};
    PCE_segments = segment_matrices{i};
    assert(isequal(size(PCE_mean), [number_subjects, number_bands]), ...
        'Incorrect mean matrix dimensions.');
    assert(isequal(size(PCE_segments), [number_subjects, number_segments, number_bands]), ...
        'Incorrect segment matrix dimensions.');
    assert(all(isfinite(PCE_mean(:))), ...
        'Missing or non-finite mean values.');
    assert(all(isfinite(PCE_segments(:))), ...
        'Missing or non-finite segment values.');
    assert(all(PCE_mean(:) >= -tol & PCE_mean(:) <= 1+tol), ...
        'Mean PC-entropy outside the expected range.');
    assert(all(PCE_segments(:) >= -tol & PCE_segments(:) <= 1+tol), ...
        'Segment PC-entropy outside the expected range.');
    PCE_mean_check = squeeze(mean(PCE_segments,2));
    assert(all(abs(PCE_mean(:) - PCE_mean_check(:)) < tol), ...
        'Incorrect temporal averages.');

end

disp('Dataset validation completed successfully.');

%% Global PCE analysis: subject classification

subject_info = readtable( fullfile(dataset_path,'subject-info.csv'), 'VariableNamingRule','preserve');
assert(height(subject_info) == number_subjects, 'Incorrect number of subjects.');

count_quality = subject_info.("Count quality");

good_idx = count_quality == 1;
poor_idx = count_quality == 0;

number_good = sum(good_idx);
number_poor = sum(poor_idx);

PCE_global_rest_good = PCE_global_rest(good_idx,:);
PCE_global_task_good = PCE_global_task(good_idx,:);
PCE_global_rest_poor = PCE_global_rest(poor_idx,:);
PCE_global_task_poor = PCE_global_task(poor_idx,:);

assert(isequal(size(PCE_global_rest_good),[26 5]));
assert(isequal(size(PCE_global_task_good),[26 5]));
assert(isequal(size(PCE_global_rest_poor),[10 5]));
assert(isequal(size(PCE_global_task_poor),[10 5]));

%% Global PCE analysis: Box plots (Fig.6 Paper)

rest_groups = {PCE_global_rest_good, PCE_global_rest_poor};
task_groups = {PCE_global_task_good, PCE_global_task_poor};
group_names = ["Good counters", "Poor counters"];

figure;
for i = 1:length(group_names)
    PCE_rest = rest_groups{i};
    PCE_task = task_groups{i};

    subplot(1,2,i);
    hold on;
    for j = 1:number_bands
        boxchart(ones(size(PCE_rest,1),1)*(j-0.18), PCE_rest(:,j), 'BoxFaceColor','r', 'BoxWidth',0.3);
        boxchart(ones(size(PCE_task,1),1)*(j+0.18), PCE_task(:,j), 'BoxFaceColor','b', 'BoxWidth',0.3);
    end
    xticks(1:number_bands);
    xticklabels(band_names);
    xlim([0.5 number_bands+0.5]);
    ylim([0 1]);
    xlabel('Frequency band');
    ylabel('PC-entropy');
    title(group_names(i));
    legend('Rest','Task','Location','best');
    grid on;
end
sgtitle('Global PC-entropy - 19 EEG channels');

%% Global PCE analysis: descriptive analysis

for i = 1:length(group_names)

    PCE_rest = rest_groups{i};
    PCE_task = task_groups{i};

    mean_rest = mean(PCE_rest,1);
    mean_task = mean(PCE_task,1);

    std_rest = std(PCE_rest,0,1);
    std_task = std(PCE_task,0,1);

    median_rest = median(PCE_rest,1);
    median_task = median(PCE_task,1);

    mean_difference = mean(PCE_task-PCE_rest,1);

    results = table(band_names(:), mean_rest(:), mean_task(:), std_rest(:), std_task(:), median_rest(:), median_task(:), mean_difference(:), ...
        'VariableNames', {'Band','Mean_Rest','Mean_Task', 'Std_Rest','Std_Task', 'Median_Rest','Median_Task', 'Mean_Difference'});
    disp(group_names(i));
    disp(results);

end

%% Frontal PCE analysis: subject classification

PCE_frontal_rest_good = PCE_frontal_rest(good_idx,:);
PCE_frontal_task_good = PCE_frontal_task(good_idx,:);

PCE_frontal_rest_poor = PCE_frontal_rest(poor_idx,:);
PCE_frontal_task_poor = PCE_frontal_task(poor_idx,:);

assert(isequal(size(PCE_frontal_rest_good),[26 5]));
assert(isequal(size(PCE_frontal_task_good),[26 5]));
assert(isequal(size(PCE_frontal_rest_poor),[10 5]));
assert(isequal(size(PCE_frontal_task_poor),[10 5]));

%% Frontal PCE analysis: Box plots (Fig.7 Paper)

rest_groups_frontal = {PCE_frontal_rest_good, PCE_frontal_rest_poor};
task_groups_frontal = {PCE_frontal_task_good, PCE_frontal_task_poor};
group_names = ["Good counters", "Poor counters"];

figure;
for i = 1:length(group_names)
    PCE_rest = rest_groups_frontal{i};
    PCE_task = task_groups_frontal{i};

    subplot(1,2,i);
    hold on;
    for j = 1:number_bands
        h_rest = boxchart(ones(size(PCE_rest,1),1)*(j-0.18), PCE_rest(:,j), 'BoxFaceColor','r', 'BoxWidth',0.3);
        h_task = boxchart(ones(size(PCE_task,1),1)*(j+0.18), PCE_task(:,j), 'BoxFaceColor','b', 'BoxWidth',0.3);
    end
    xticks(1:number_bands);
    xticklabels(band_names);
    xlim([0.5 number_bands+0.5]);
    ylim([0 1]);
    xlabel('Frequency band');
    ylabel('PC-entropy');
    title(group_names(i));
    legend([h_rest,h_task], {'Rest','Task'},'Location','best');
    grid on;
end
sgtitle('Frontal PC-entropy - 7 EEG channels');

%% Frontal PCE analysis: descriptive analysis

for i = 1:length(group_names)

    PCE_rest = rest_groups_frontal{i};
    PCE_task = task_groups_frontal{i};

    mean_rest = mean(PCE_rest,1);
    mean_task = mean(PCE_task,1);

    std_rest = std(PCE_rest,0,1);
    std_task = std(PCE_task,0,1);

    median_rest = median(PCE_rest,1);
    median_task = median(PCE_task,1);

    mean_difference = mean(PCE_task-PCE_rest,1);

    results = table(band_names(:), mean_rest(:), mean_task(:), std_rest(:), std_task(:), median_rest(:), median_task(:), mean_difference(:), ...
        'VariableNames', {'Band','Mean_Rest','Mean_Task', 'Std_Rest','Std_Task', 'Median_Rest','Median_Task', 'Mean_Difference'});
    disp(group_names(i));
    disp(results);
end

%% Statistical analysis: Wilcoxon signed-rank test

rest_configurations = {PCE_global_rest_good, PCE_global_rest_poor, PCE_frontal_rest_good, PCE_frontal_rest_poor};
task_configurations = {PCE_global_task_good, PCE_global_task_poor, PCE_frontal_task_good, PCE_frontal_task_poor};
configuration_names = ["Global - Good", "Global - Poor", "Frontal - Good", "Frontal - Poor"];
number_configurations = length(configuration_names);

p_values = zeros(number_configurations,number_bands);

for i = 1:number_configurations

    PCE_rest = rest_configurations{i};
    PCE_task = task_configurations{i};

    for j = 1:number_bands
        p_values(i,j) = signrank(PCE_rest(:,j), PCE_task(:,j), 'tail','both');
    end

end

results_wilcoxon = array2table(p_values, 'VariableNames',cellstr(band_names), 'RowNames',cellstr(configuration_names));
disp(results_wilcoxon);

%% Statistical analysis: FDR correction

alpha = 0.05;

q_values = fdr_correction(p_values);

significant = q_values <= alpha;

results_fdr = array2table(q_values, 'VariableNames',cellstr(band_names), 'RowNames',cellstr(configuration_names));
results_significance = array2table(significant, 'VariableNames',cellstr(band_names), 'RowNames',cellstr(configuration_names));
disp('FDR-adjusted p-values:');
disp(results_fdr);
disp('Statistically significant differences:');
disp(results_significance);

%% Final EEG PCE analysis: Box plots with FDR significance

region_names = ["Global", "Frontal"];
group_names = ["Good counters", "Poor counters"];

rest_configurations = {PCE_global_rest_good, PCE_global_rest_poor, PCE_frontal_rest_good, PCE_frontal_rest_poor};
task_configurations = {PCE_global_task_good, PCE_global_task_poor, PCE_frontal_task_good, PCE_frontal_task_poor};

for i = 1:length(region_names)

    figure;
    for j = 1:length(group_names)

        configuration_idx = (i-1)*2+j;
        PCE_rest = rest_configurations{configuration_idx};
        PCE_task = task_configurations{configuration_idx};

        subplot(1,2,j);
        hold on;
        for k = 1:number_bands
            h_rest = boxchart( ones(size(PCE_rest,1),1)*(k-0.18), PCE_rest(:,k), 'BoxFaceColor','r', 'BoxWidth',0.3);
            h_task = boxchart( ones(size(PCE_task,1),1)*(k+0.18), PCE_task(:,k), 'BoxFaceColor','b', 'BoxWidth',0.3);
            
            q = q_values(configuration_idx,k);
            if q <= 0.001
                stars = '***';
            elseif q <= 0.01
                stars = '**';
            elseif q <= 0.05
                stars = '*';
            else
                stars = '';
            end

            if ~isempty(stars)
                y = max([PCE_rest(:,k); PCE_task(:,k)]) + 0.03;
                plot([k-0.18 k-0.18 k+0.18 k+0.18], [y-0.01 y y y-0.01], 'k','LineWidth',1.2);
                text(k,y+0.015,stars, 'HorizontalAlignment','center', 'FontSize',14, 'FontWeight','bold');
            end

        end

        xticks(1:number_bands);
        xticklabels(band_names);
        xlim([0.5 number_bands+0.5]);
        ylim([0 1.1]);
        xlabel('Frequency band');
        ylabel('PC-entropy');
        title(group_names(j));
        legend([h_rest,h_task], {'Rest','Task'},'Location','best');
        grid on;

    end

    if i == 1
        figure_title = 'Global PC-entropy - 19 EEG channels';
    else
        figure_title = 'Frontal PC-entropy - 7 EEG channels';
    end

    sgtitle({figure_title, '* q <= 0.05; ** q <= 0.01; *** q <= 0.001'});

end