clc;
clear;

% Folder organization:
% Data_folder: (1) preprocessed_data [preprocessed nifti files for each subject]
%                      (2) censor_file [files containing 0 and 1 values]
% mask_folder: SGC_mask, Without DLPFC mask; DLPFC mask
% Interm_folder (output folder): 
%                Sub_sgcFCmap [sgACC FC maps for each subject; mean sgACC FC map; weights]
%                sub_timeseries [timeseries of each voxel outside the DLPFC]
%                WeightedTimeseries [weighted timeseries representing SGC]
%                DLPFC_timeseries [extracted timeseries for DLPFC voxels]
%                DLPFC_correlation [correlations between weightedTimeseries and DLPFC voxels]

% Set up folder paths
wkdir = 'TargetCalc';
Mask_folder=fullfile(wkdir,'Mask_folder');

%%% Define folders
Data_folder = fullfile(wkdir,'Data_folder','preprocessed_data'); %% preprocessed fMRI data
censor_folder = fullfile(wkdir,'Data_folder','censor_file'); %% censor txt file
out_folder = fullfile(wkdir, 'Interm_folder'); %%  output folder

%%% Define masks
Mask_noDLPFC = fullfile(Mask_folder, 'Without_DLPFC_maskres.nii');
Mask_DLPFC = fullfile(Mask_folder, 'DLPFC_mask_GMres.nii');
Mask_sgACC = fullfile(Mask_folder, 'sgACC_maskres.nii');
SGC_FCmap = fullfile(out_folder,'Sub_sgcFCmap','SGC_FCmean.nii');

%%% Define threshold
threshold = [0.1:0.1:1];
%%% Whether to censor timeseries, 1 = censor, 0 = no censor
censor = 1;

% Create necessary directories
% output_dirs = {
%     fullfile(wkdir, 'Interm_folder', 'DLPFC_correlation'),...
%     fullfile(wkdir, 'Interm_folder', 'DLPFC_timeseries'),...
%     fullfile(wkdir, 'Interm_folder', 'SGC_FC_weight'),...
%     fullfile(wkdir, 'Interm_folder', 'sub_timeseries'),...
%     fullfile(wkdir, 'Interm_folder', 'WeightedTimeseries')
% };
% for dir = output_dirs
%    if exist(dir{1}, 'dir')
%        rmdir(dir{1},'s');
%    end
%        mkdir(dir{1});
% end

%%%%%%%%%% prepare mean sgACC FC map%%%%%%%%%%
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
sublist = importdata(fullfile(wkdir, 'sublist_depression.txt'));
output_dir = fullfile(wkdir, 'Interm_folder', 'Sub_sgcFCmap');
    if exist(output_dir, 'dir')
        rmdir(output_dir, 's');  % Remove the directory and all of its content
    end
    mkdir(output_dir);  % Create a new empty directory
for i = 1:numel(sublist)
     % Main processing function for individual sgACC FC map calculation
     sub = sublist{i};
     preprocessed_data = fullfile(Data_folder, [sub,'_rbs5nwra_rest.nii']);
     censor_file = fullfile(censor_folder, [sub,'_bs5wra_censor0.5.txt']);
     calculate_sgACC_FC(wkdir, Mask_folder, sub, Mask_sgACC, preprocessed_data, censor, censor_file);
end
%%%%% calculate mean SGC FC map
allsubmapsdir = fullfile(wkdir,'Interm_folder','Sub_sgcFCmap','*sgcFCmap.nii');
%allsubmaps = unix(['ls ',allsubmapsdir]);
mean_sgACCFC_outname = fullfile(wkdir,'Interm_folder','Sub_sgcFCmap','SGC_FCmean.nii');
mean_sgACCFC_command = unix(sprintf('3dMean -prefix %s %s', mean_sgACCFC_outname, allsubmapsdir));
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%

%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
%%%%%%%%%% generate targets%%%%%%%%%%%%%%%%
output_dirs_SGCW = {
    fullfile(wkdir, 'Interm_folder', 'sub_timeseries'),...
    fullfile(wkdir, 'Interm_folder', 'WeightedTimeseries')
    };
    for dir = output_dirs_SGCW
        if exist(dir{1}, 'dir')
            rmdir(dir{1},'s');
        end
        mkdir(dir{1});
    end

output_dirs_DLPFCcor = {
    fullfile(wkdir, 'Interm_folder', 'DLPFC_timeseries'),...
    fullfile(wkdir, 'Interm_folder', 'DLPFC_correlation')
    };
    for dir = output_dirs_DLPFCcor
        if exist(dir{1}, 'dir')
            rmdir(dir{1},'s');
        end
        mkdir(dir{1});
    end
    
%%%%% calculate weighted timeseries
for i = 1:numel(sublist)
     sub = sublist{i};
     preprocessed_data = fullfile(Data_folder, [sub,'_rbs5nwra_rest.nii']);
     censor_file = fullfile(censor_folder,[sub,'_bs5wra_censor0.5.txt']);
     SGC_weightedTseries(wkdir, sub, Mask_noDLPFC, SGC_FCmap, preprocessed_data, censor, censor_file);
     for thr = threshold
         DLPFC_corr(wkdir, sub, preprocessed_data, Mask_DLPFC, thr, censor, censor_file)
     end
end

function calculate_sgACC_FC(wkdir, Mask_folder, sub, Mask_sgACC, preprocessed_data, censor, censor_file)
    % This function calculates the functional connectivity between sgACC and the whole brain using AFNI's 3dDeconvolve.
    % wkdir: working directory
    % sub: subject identifier
    % Mask_sgACC: path to sgACC mask
    % preprocessed_data: path to the preprocessed functional data
    % censor: if 1, apply censoring using the censor file
    % censor_file: path to the censor file (if censor == 1)
    
    % Create necessary output directories
    output_dir = fullfile(wkdir, 'Interm_folder', 'Sub_sgcFCmap');
    wholebrain_mask = fullfile( Mask_folder, 'Hepi_maskres.nii');
    
    % Define the regression output file for each subject
    output_file = fullfile(output_dir, [sub, '_sgcRegremap.nii']);
    
    % Extract the time series from the sgACC mask using 3dmaskave
    ts_file = fullfile(output_dir, [sub, '_sgACC_ts.1D']);
    extract_ts_command = sprintf('3dmaskave -mask %s -quiet %s > %s', Mask_sgACC, preprocessed_data, ts_file);
    unix(extract_ts_command);  % Execute the command to extract time series

    % Construct the 3dDeconvolve command
    if censor == 1
        base_command = sprintf('3dDeconvolve -censor %s -input %s -mask %s -polort 2 -num_stimts 1 -stim_file 1 %s -stim_label 1 sgACC -tout -rout -bucket %s', ...
            censor_file, preprocessed_data, wholebrain_mask, ts_file, output_file);
    else
        base_command = sprintf('3dDeconvolve -input %s -mask %s -polort 2 -num_stimts 1 -stim_file 1 %s -stim_label 1 sgACC -tout -rout -bucket %s', ...
            preprocessed_data, wholebrain_mask, ts_file, output_file);
    end
    
    % Execute the command
    unix(base_command);
    
    % convert regression map to r map
    routput_file = fullfile(output_dir,[sub,'_sgcFCmap.nii']);
    cor_command = sprintf('3dcalc -a %s''[4]'' -b %s''[2]'' -expr ''ispositive(b)*sqrt(a)-isnegative(b)*sqrt(a)'' -prefix %s -overwrite',...
        output_file, output_file, routput_file);
    unix(cor_command);

    % Output a message to confirm that the calculation is done
    fprintf('Functional connectivity map for subject %s has been saved to %s\n', sub, routput_file);
end

%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
% Function to calculate weighted timeseries
function SGC_weightedTseries(wkdir, sub, Mask_noDLPFC, SGC_FCmap, preprocessed_data, cens, rm_tmfile)
    dirfolder = wkdir;
    noDLPFC_mask = Mask_noDLPFC;
    FCmap_SGC = SGC_FCmap;
    outfolder = fullfile(dirfolder, 'Interm_folder');
 
    unix(['3dmaskdump -mask ', noDLPFC_mask, ' -noijk -xyz ', FCmap_SGC, ' > ', fullfile(outfolder,  'Sub_sgcFCmap', 'FC_weight.txt')]);
    weightCoeOrig = load(fullfile(outfolder, 'Sub_sgcFCmap', 'FC_weight.txt'));
    rowToRemoveFromWeight = weightCoeOrig(:, 4) == 0;  % Remove rows with value of 0

    % Extract voxel timeseries from noDLPFC mask for each subject
    unix(['3dmaskdump -mask ', noDLPFC_mask, ' -noijk -xyz ', preprocessed_data, ' > ', fullfile(outfolder, 'sub_timeseries', [sub,'.txt'])]);
    subTimesData = load(fullfile(outfolder, 'sub_timeseries', [sub, '.txt']));
        
    % Find rows with all values of 0
    sumSubTimeData = sum(subTimesData(:, 4:end), 2);
    rowsToRemoveFromSubTime = sumSubTimeData == 0;
        
    % Combine index of rows with weight of 0 or timeseries of 0
    rowsToRemove = rowToRemoveFromWeight | rowsToRemoveFromSubTime;
        
    % Remove those rows(voxels) from weights and timeseries variables
    weightCoeOrig(rowsToRemove, :) = [];
    subTimesData(rowsToRemove, :) = [];
    
    % Remove censored time points
    censordata = importdata(rm_tmfile);
    if cens == 1
        rm_tmpoints = find(censordata == 0);
        subTimesData(:, rm_tmpoints + 3) = [];
    end

    % Calculate weighted timeseries of each subject
    weightedTimeseries = zeros(1, size(subTimesData, 2) - 3);
    for j = 1:size(weightCoeOrig, 1)
            weightedTimeseries = weightCoeOrig(j, 4) * subTimesData(j, 4:end) + weightedTimeseries;
    end
    weightedTimeseries= weightedTimeseries / sum(weightCoeOrig(:, 4));

    % Save weighted timeseries
    save(fullfile(outfolder, 'WeightedTimeseries', [sub, '.mat']), 'weightedTimeseries');
end

%%%%%%%%% Function to calculate DLPFC correlation
function DLPFC_corr(wkdir, sub, preprocessed_data, Mask_DLPFC, thr, cens, rm_tmfile)
    dirfolder = wkdir;
    DLPFC_mask = Mask_DLPFC;
    outfolder = fullfile(dirfolder, 'Interm_folder');
   
    % Extract timeseries from DLPFC mask
    unix(['3dmaskdump -mask ', DLPFC_mask, ' -noijk -xyz ', preprocessed_data, ' > ', fullfile(outfolder, 'DLPFC_timeseries', [sub, '_DLPFC.txt'])]);
        
    % Calculate correlation between weighted SGC timeseries and DLPFC voxels
    DLPFC_data = load(fullfile(outfolder, 'DLPFC_timeseries', [sub, '_DLPFC.txt']));
    weightSGC = load(fullfile(outfolder, 'WeightedTimeseries', [sub, '.mat']));

    % Remove censored time points
    censordata = importdata(rm_tmfile);
    if cens == 1
        rm_tmpoints = find(censordata == 0);
        DLPFC_data(:, rm_tmpoints + 3) = [];
    end
    corrmatrix = corr(weightSGC.weightedTimeseries', DLPFC_data(:, 4:end)');
        
    DLPFC_correlation = [DLPFC_data(:, 1:3), corrmatrix'];
    DLPFC_correlation(isnan(DLPFC_correlation(:, 4)), :) = [];

    % Write DLPFC correlation values to txt files
    write_matrix_to_txt(fullfile(outfolder, 'DLPFC_correlation', [sub, '_DLPFCcor.txt']), DLPFC_correlation);

    % Select the top thr% most anti-correlated DLPFC voxels
    [~, idx] = sort(DLPFC_correlation(:, 4));
    sortedDLPFC_correlation = DLPFC_correlation(idx, :);
    negativeRows = sortedDLPFC_correlation(sortedDLPFC_correlation(:, 4) < 0, :);
    numRows = max(1, floor(thr * size(negativeRows, 1)));
    selectedRows = negativeRows(1:numRows, :);

    write_matrix_to_txt(fullfile(outfolder, 'DLPFC_correlation', [sub, '_DLPFCcor_neg_', num2str(thr), '.txt']), selectedRows);

    % %%%Use 3dUndump and 3dClusterize to process
    % create nifti file with thresholded voxels which displayed the most
    % negative correlation with SGC timeseries
    unix(['3dUndump -master ', preprocessed_data, ' -xyz -orient RAI -datum float -prefix ', ...
              fullfile(outfolder, 'DLPFC_correlation', [sub, '_DLPFCcor_negthr', num2str(thr), '.nii']), ' ', ...
              fullfile(outfolder, 'DLPFC_correlation', [sub, '_DLPFCcor_neg_', num2str(thr), '.txt'])]);
   % clustering
    unix(['3dClusterize -inset ', fullfile(outfolder, 'DLPFC_correlation', [sub, '_DLPFCcor_negthr', num2str(thr), '.nii']), ...
              ' -NN 3 -bisided -0.0001 0.0001 -idat 0 -ithr 0 -pref_map ', ...
              fullfile(outfolder, 'DLPFC_correlation', [sub, '_clust_', num2str(thr), '.nii']), ' -1Dformat > ', ...
              fullfile(outfolder, 'DLPFC_correlation', [sub, '_clust_', num2str(thr), '.txt'])]);

    unix(['grep -v ''#'' ', fullfile(outfolder, 'DLPFC_correlation', [sub, '_clust_', num2str(thr), '.txt']), ...
              ' | awk ''{print $2,$3,$4}'' | head -n 1 > ', ...
              fullfile(outfolder, 'DLPFC_correlation', [sub, '_clustLargest_', num2str(thr), '.txt'])]);
end

% Function to write a matrix to a txt file
function write_matrix_to_txt(filename, matrix)
    fid = fopen(filename, 'wt');
    for a = 1:size(matrix, 1)
        fprintf(fid, '%.4f ', matrix(a, :));
        fprintf(fid, '\n');
    end
    fclose(fid);
end