clc;
clear;
% Folder organization:
% Data_folder: (1) preprocessed_data [preprocessed nifti files for each subject]
%                      (2) censor_file [files containing 0 and 1 values]
% Mask: SGC_mask; DLPFC mask
% Interm_folder (output folder): 
%                Sub_sgcFCmap [sgACC FC maps for each subject; mean sgACC FC map; weights]
%                sub_timeseries [timeseries of each voxel outside the DLPFC]
%                WeightedTimeseries [weighted timeseries representing SGC]
%                Mask_timeseries [extracted timeseries for each voxel within the ROI]
%                Mask_clusterres [clustering information, representative timeseries and coordinates]


wkdir = 'TargetCalc';

%%% Define mask
Mask46_name = 'DLPFC';
Mask25_name = 'BA25';
Mask_BA46 = fullfile(wkdir, 'Mask', [Mask46_name, '_mask_GMres.nii']);
Mask_BA25 = fullfile(wkdir, 'Mask', [Mask25_name, '_resp.nii']);

%%% Define folders
Data_folder = fullfile(wkdir, 'Data_folder', 'preprocessed_data'); %% preprocessed fMRI data
censor_folder = fullfile(wkdir, 'Data_folder', 'censor_file'); %% censor txt file
out_folder = fullfile(wkdir, 'Interm_folder'); %%  output folder

%%% Whether to censor timeseries, 1 = censor, 0 = no censor
censor = 1;

%%% Create output directories
output_dirs = {fullfile(out_folder, [Mask46_name, '_timeseries']), ...
               fullfile(out_folder, [Mask25_name, '_timeseries']), ...
               fullfile(out_folder, [Mask46_name, '_clusterres']), ...
               fullfile(out_folder, [Mask25_name, '_clusterres']), ...
               fullfile(out_folder, 'Parameters'), ...
               fullfile(out_folder, 'Decision')};
for dir = output_dirs
    if exist(dir{1}, 'dir')
        rmdir(dir{1},'s');
    end
        mkdir(dir{1});
end

%%% Load sublist
sublist = importdata(fullfile(wkdir, 'sublist_depression.txt'));

for i = 1:numel(sublist)
    %%%%% Get timeseries from masks %%%%%
    sub = sublist{i};
    preprocessed_data = fullfile(Data_folder, [sub, '_rbs5nwra_rest.nii']);
    
    ExtractTimeSeries(preprocessed_data, sub, Mask_BA46, Mask46_name, fullfile(out_folder, [Mask46_name, '_timeseries']));
    ExtractTimeSeries(preprocessed_data, sub, Mask_BA25, Mask25_name, fullfile(out_folder, [Mask25_name, '_timeseries']));
    
    %%%%% Clustering %%%%%
    BA46_timeseries = load(fullfile(out_folder, [Mask46_name, '_timeseries'], [sub, '_', Mask46_name, '_timeseries.txt']));
    BA25_timeseries = load(fullfile(out_folder, [Mask25_name, '_timeseries'], [sub, '_', Mask25_name, '_timeseries.txt']));
    censor_file = load(fullfile(censor_folder, [sub, '_bs5wra_censor0.5.txt']));
    
    calc_medialseries(BA46_timeseries, Mask46_name, sub, censor_file, censor, fullfile(out_folder, [Mask46_name, '_clusterres']));
    calc_medialseries(BA25_timeseries, Mask25_name, sub, censor_file, censor, fullfile(out_folder, [Mask25_name, '_clusterres']));
    
    %%%%% Calculate three parameters %%%%%
    BA46_sbunittime = load(fullfile(out_folder, [Mask46_name, '_clusterres'], [sub, '_', Mask46_name, '_cluster_representts.mat']));
    BA25_sbunittime = load(fullfile(out_folder, [Mask25_name, '_clusterres'], [sub, '_', Mask25_name, '_cluster_representts.mat']));
    BA46_sbunitinfo = load(fullfile(out_folder, [Mask46_name, '_clusterres'], [sub, '_', Mask46_name, '_subunit_inform.mat']));
    BA25_sbunitinfo = load(fullfile(out_folder, [Mask25_name, '_clusterres'], [sub, '_', Mask25_name, '_subunit_inform.mat']));
    
    para_cal(BA25_sbunittime.cor_medial_series, BA46_sbunittime.cor_medial_series, BA25_sbunitinfo.subunit_inform, BA46_sbunitinfo.subunit_inform, sub, fullfile(out_folder, 'Parameters'));
    
    %%%%% Decision Making %%%%%
    BA46_sbmedialtime = load(fullfile(out_folder, [Mask46_name, '_clusterres'], [sub, '_', Mask46_name, '_cluster_medialts.mat']));
    BA46_sbunittime = load(fullfile(out_folder, [Mask46_name, '_clusterres'], [sub, '_', Mask46_name, '_cluster_representts.mat']));
    BA46_sbunitcoor = load(fullfile(out_folder, [Mask46_name, '_clusterres'], [sub, '_', Mask46_name, '_cluster_coor.mat']));
    BA46_sbunitinfo = load(fullfile(out_folder, [Mask46_name, '_clusterres'], [sub, '_', Mask46_name, '_subunit_inform.mat']));
    p1 = load(fullfile(out_folder, 'Parameters', [sub, '_subunitcorsize.mat']));
    p2 = load(fullfile(out_folder, 'Parameters', [sub, '_subunitsize.mat']));
    p3 = load(fullfile(out_folder, 'Parameters', [sub, '_subunitconcentraion.mat']));
    
    decisionMaking(BA46_sbunitcoor.cor_medial_coord, BA46_sbunittime.cor_medial_series, BA46_sbmedialtime.medial_series, BA46_sbunitinfo.subunit_inform, p1.parameter1_cor_size, p2.parameter2_dlPFCsize, p3.parameter3_concentration, sub, fullfile(out_folder, 'Decision'));
end

%%%%%%%%%%%%%%%%%%%%%%%%%%
%%%%%%% Extract timeseries from BA46 and BA25 %%%%%%%
function ExtractTimeSeries(data, sub, mask, mask_name, outfolder)
    outfilename = fullfile(outfolder, [sub, '_', mask_name, '_timeseries.txt']);
    unix(['3dmaskdump -mask ', mask, ' -noijk -xyz ', data, ' > ', outfilename]);
end

%%%%%%%%%%%%%%%%%%%%%%%%%%
%%%%%%%% Calculate Medial Series %%%%%%%%
function calc_medialseries(data, mask_name, sub, rm_tmfile, cens, outfolder)
    % Delete rows (voxels) with all zero values in timeseries
    rowsToDelete = all(data(:, 4:end) == 0, 2);
    nozeros_rawdata = data;
    nozeros_rawdata(rowsToDelete, :) = [];

    % Remove censored time points
    if cens == 1
        rm_tmpoint = find(rm_tmfile == 0);
        nozeros_rawdata(:, rm_tmpoint + 3) = [];
    end

    % Compute Spearman correlation matrix
    n_voxels = size(nozeros_rawdata, 1);
    colmatrix = corr(nozeros_rawdata(:, 4:end)', 'Type', 'Spearman');
    
    % Hierarchical clustering
    X = 1 - colmatrix; % change correlation matrix to distance matrix
    X(eye(size(X)) == 1) = 0;  % Set diagonal to 0
    Y_square = squareform(X);
    Z = linkage(Y_square, 'complete');
    clusters = cluster(Z, 'cutoff', 0.5, 'criterion', 'distance');
    subunit_inform = [nozeros_rawdata(:, 1:3), clusters];

    % Calculate representative time series
    clustersize = max(clusters);
    medial_series = zeros(clustersize, size(nozeros_rawdata, 2) - 3);
    cor_medial_series = zeros(clustersize, size(nozeros_rawdata, 2) - 3);
    cor_medial_coord = zeros(clustersize, 3);
    
    for i = 1:clustersize
        current_series = nozeros_rawdata(clusters == i, 4:end);
        current_coord = nozeros_rawdata(clusters == i, 1:3);
        
        % Find median series
        medial_series(i, :) = median(current_series, 1);
        
        % Find most correlated series
        cor_medial_value = corr(current_series', medial_series(i, :)');
        [~, max_index] = max(cor_medial_value);
        cor_medial_series(i, :) = current_series(max_index, :);
        cor_medial_coord(i, :) = current_coord(max_index, :);
    end

    % Save results
    save(fullfile(outfolder, [sub, '_', mask_name, '_cluster_coor']), 'cor_medial_coord');
    save(fullfile(outfolder, [sub, '_', mask_name, '_cluster_representts']), 'cor_medial_series');
    save(fullfile(outfolder, [sub, '_', mask_name, '_subunit_inform']), 'subunit_inform');
    save(fullfile(outfolder, [sub, '_', mask_name, '_cluster_medialts']), 'medial_series');
end

%%%%% calculate three parameters for decision making%%%%%
function para_cal(sgACC_subunittime, dlpfc_subunittime, sgACC_subunitinfo, dlpfc_subunitinfo, sub, outfolder)
    sgACC_cormedial_tmseries = sgACC_subunittime;
    dlpfc_cormedial_tmseries = dlpfc_subunittime;

    % Calculate functional connectivity matrix
    subunitFC = corr(sgACC_cormedial_tmseries', dlpfc_cormedial_tmseries');

    % parameter1: correlation * size of sgACC
    subunit_sgACC_tb = tabulate(sgACC_subunitinfo(:, 4));
    subunit_sgACC_size = subunit_sgACC_tb(:, 2);
    parameter1_cor_size = -subunitFC' * subunit_sgACC_size;

    % parameter2: size of dlPFC
    subunit_dlPFC_tb = tabulate(dlpfc_subunitinfo(:, 4));
    parameter2_dlPFCsize = subunit_dlPFC_tb(:, 2);

    % parameter3: spatial concentration
    parameter3_concentration = zeros(max(dlpfc_subunitinfo(:, 4)), 1);
    for i = 1:max(dlpfc_subunitinfo(:, 4))
        clustermatrix = dlpfc_subunitinfo(dlpfc_subunitinfo(:, 4) == i, :);
        cluster_coord_matrix = clustermatrix(:, 1:3);
        if size(cluster_coord_matrix, 1) == 1
            parameter3_concentration(i) = 0;
        else
            distancematrix = pdist2(cluster_coord_matrix, cluster_coord_matrix);
            upper_triangle_values = nonzeros(triu(distancematrix, 1));
            mean_distance = mean(upper_triangle_values);
            parameter3_concentration(i) = parameter2_dlPFCsize(i) / mean_distance;
        end
    end

    % Save parameters
    save(fullfile(outfolder, [sub, '_subunitcorsize']), 'parameter1_cor_size');
    save(fullfile(outfolder, [sub, '_subunitsize']), 'parameter2_dlPFCsize');
    save(fullfile(outfolder, [sub, '_subunitconcentraion']), 'parameter3_concentration');
end

function decisionMaking(dlpfc_cormedial_coord, dlpfc_cormedial_tmseries, dlpfc_medial_series, dlpfc_subunit, parameter1_cor_size, parameter2_dlPFCsize, parameter3_concentration, sub, outfolder)
    parameters = [parameter1_cor_size, parameter2_dlPFCsize, parameter3_concentration];
    z_parameters = zscore(parameters);
    z_final = sum(z_parameters, 2);
    [~, max_target] = max(z_final);

    % Optimal target
    target_coord = dlpfc_cormedial_coord(max_target, :);
    target_timeseries = dlpfc_cormedial_tmseries(max_target, :);
    target_median_timeseries = dlpfc_medial_series(max_target, :);
    corr_with_median = corr(target_median_timeseries', target_timeseries');
    target_info = parameters(max_target, :);
    target_subunit = dlpfc_subunit(dlpfc_subunit(:, 4) == max_target, 1:3);

    % Save target information
    save(fullfile(outfolder, [sub, '_OptimalTarget']), 'target_coord', 'target_timeseries', 'target_median_timeseries', 'corr_with_median', 'target_info', 'target_subunit');
end
