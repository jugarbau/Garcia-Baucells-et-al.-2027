function[Seq2, Seq3, NSequences] = processCentrosomeImages(NameString, MovieIndex, pxSize, NZSteps, Zspacing, syncTimePointStr, fig_str)

% Locate and go through folders
FolderPath = cd;
DirOutput = dir(strcat(FolderPath,'/', NameString));
FileNames = {DirOutput.name}';
FolderName = strcat(FolderPath,'/',FileNames{MovieIndex});
cd(FolderName);
CellPath = cd;
S = dir;
NSequences = sum([S(~ismember({S.name},{'.','..'})).isdir]);

if contains(FolderPath, 'Two')
    sz_factor = [0.7; 1];
elseif contains(FolderPath, 'Four') || contains(FolderPath, '8-16') || contains(FolderPath, 'Higher')
    sz_factor = [0.4; 0.8];
else
    sz_factor = [1; 1]; 
end

%% Determine camera background outside the embryo
SeqString = 'Seq*';
DirSequences = dir(strcat(CellPath,'/', SeqString));
SeqNames = {DirSequences.name}';
cd(strcat(CellPath,'/',SeqNames{1}));
movPath = cd;

% Run background determination only if the Results_background folder
% does not exist or is empty
if exist([movPath,'/Results_background'], 'file') == 7 && ~isempty([movPath,'/Results_background'])
    cd ..
else
    cd(CellPath)
    determine_camera_bkg(NSequences)
end
close all

%% Save processed movie and metadata
tic
for i = 1:NSequences
    save_movie_GFP(NZSteps, SeqString, i);
end
toc

% Save metadata for each sequence
for i = 1:NSequences
    [tempSyncTimePoint] = save_metadata(SeqString, i, syncTimePointStr); 
    if ~isnan(tempSyncTimePoint) 
        syncTimePointFolder = i; 
        syncTimePoint = tempSyncTimePoint; 
    end
end

% Find MetaphaseOnset only if the synchronization time point is CytokinesisOnset
if strcmp(syncTimePointStr, 'CytokinesisOnset')
    [folderWithFile] = find_MetaphaseOnset();
else
    disp(['Synchronization time point is ', syncTimePointStr, '. Skipping find_MetaphaseOnset.']);
end

%% Save bleach correction factor
bleach_correction_exp_fit(SeqString, NSequences, NZSteps); % Exponential fit
close all

%% Identify embryo posterior
% Read embryo posterior coordinates from last movie sequence
[Posterior] = posterior_coordinates(SeqString, i);

%% Pre-define centrosome and embryo background coordinates
for i = 1:NSequences
    save_centrosome_coordinates(SeqString, i, syncTimePointStr);
    save_embryo_bkg_coordinates(SeqString, i, syncTimePointStr);
end 

%% Centrosome segmentation
% Pause execution at specific points to visualize the centrosome segmentation process
if contains(fig_str,'on')
    dbstop in AP_embryo_axis at 103
    dbstop in centrosome_segmentation at 146 % Visualize embryo background square
    dbstop in centrosome_segmentation at 359 % 2D ellipse fit
    dbstop in centrosome_segmentation at 403 % Watershed transform 
    dbstop in processCentrosomeImages at 185
end

for i = 1:NSequences
    if strcmp(syncTimePointStr, 'CytokinesisOnset')
        folderNumber = str2double(regexprep(folderWithFile, '\D*', '')); % Extract the numerical part from folder name
        tf = strcmp(folderWithFile,SeqNames{i});
        if tf == 1
            result_var = 1; % MetaphaseOnset.txt is in Seq folder
        elseif folderNumber < i
            result_var = 2; % MetaphaseOnset.txt in previous folder
        else
            result_var = 0;
        end
    else
        result_var = 0;
    end

    % Run centrosome segmentation
    [Seq2D(i), Seq3D(i)] = centrosome_segmentation(SeqString, i, pxSize, NZSteps, Zspacing, sz_factor, fig_str, result_var, syncTimePointStr);
end

%% Define centrosomes relative to the posterior coordinates
for i = 1:NSequences
    % Find the closest points in Seq2D(i) relative to the posterior coordinates
    [closest_points, num_rows] = find_closest_points(Seq2D(i), Posterior);

    for j = 1:num_rows
        % Check if the centrosome assignment needs swapping
        if closest_points(j) == 1 || closest_points(j) == 0
            % Skip swapping for already correct assignments or invalid cases
        else
            % Swap the metrics for the two centrosomes
            Seq2D(i).Radius(j,[1 2]) = Seq2D(i).Radius(j,[2 1]);
            Seq2D(i).RadiusRProfile(j,[1 2]) = Seq2D(i).Radius(j,[2 1]);
            Seq2D(i).MaskArea(j,[1 2]) = Seq2D(i).MaskArea(j,[2 1]);
            Seq2D(i).MeanIntensity(j,[1 2]) = Seq2D(i).MeanIntensity(j,[2 1]);
            Seq2D(i).SumIntensity(j,[1 2]) = Seq2D(i).SumIntensity(j,[2 1]);
            Seq2D(i).Itotal(j,[1 2]) = Seq2D(i).Itotal(j,[2 1]);
            Seq2D(i).VolumeSphere(j,[1 2]) = Seq2D(i).VolumeSphere(j,[2 1]);
            Seq2D(i).EllipseArea(j,[1 2]) = Seq2D(i).EllipseArea(j,[2 1]);
            Seq2D(i).Circularity(j,[1 2]) = Seq2D(i).Circularity(j,[2 1]);
            Seq2D(i).Cir_perfect(j,[1 2]) = Seq2D(i).Cir_perfect(j,[2 1]);
            Seq2D(i).AspectRatio(j,[1 2]) = Seq2D(i).AspectRatio(j,[2 1]);
            Seq2D(i).Centroid_X(j,[1 2]) = Seq2D(i).Centroid_X(j,[2 1]);
            Seq2D(i).Centroid_Y(j,[1 2]) = Seq2D(i).Centroid_Y(j,[2 1]);
            Seq2D(i).PlaneDistance(j,[1 2]) = Seq2D(i).PlaneDistance(j,[2 1]);
            Seq2D(i).centrosomeToAPAngle(j,[1 2]) = Seq2D(i).centrosomeToAPAngle(j,[2 1]);
            Seq2D(i).centrosomeToSpindleAngle(j,[1 2]) = Seq2D(i).centrosomeToSpindleAngle(j,[2 1]);
            Seq2D(i).centrosomeToAPDistance(j,[1 2]) = Seq2D(i).centrosomeToAPDistance(j,[2 1]);
            Seq2D(i).centrosomeDistToCortex(j,[1 2]) = Seq2D(i).centrosomeDistToCortex(j,[2 1]);

            Seq3D(i).MeanIntensity(j,[1 2]) = Seq3D(i).MeanIntensity(j,[2 1]);
            Seq3D(i).SumIntensity(j,[1 2]) = Seq3D(i).SumIntensity(j,[2 1]);
            Seq3D(i).Volume(j,[1 2]) = Seq3D(i).Volume(j,[2 1]);
            Seq3D(i).Radius(j,[1 2]) = Seq3D(i).Radius(j,[2 1]);
        end
    end
end

%% Synchronize time with respect to a reference timepoint 
% Convert Seq2D and Seq3D structures into standard structures
Seq2 = cell2struct(struct2cell(Seq2D), fieldnames(Seq2D));
Seq3 = cell2struct(struct2cell(Seq3D), fieldnames(Seq3D));

% Retrieve the synchronization time point 
SynchrTime = Seq2(syncTimePointFolder).Timestamps(syncTimePoint, 1);

% Loop through each sequence to compute the time relative to synchronization
Seq_l = nan(1, NSequences);
for i = 1:NSequences
    Seq_l(i) = length(Seq2(i).Radius(:, 1));
    Time = seconds(Seq2(i).Timestamps - SynchrTime);
    Seq2(i).Time = Time;
end

% Handle edge cases where the last sequence has extra time points
if length(Seq2(end).Time) > Seq_l(end)
    Seq2(end).Time = Seq2(end).Time(1:Seq_l(end)); % Truncate extra time points
end
close all;

%% Plot centrosome radii over time
% if strcmp(fig_str, 'on')
    % Loop through sequences to plot the radii of posterior and anterior centrosomes
    for i = 1:NSequences
        % 2D radius
        plot(Seq2(i).Time, Seq2(i).Radius(:, 1), 'Color', [0, 0.4470, 0.7410], 'LineWidth', 1.2); % Posterior centrosome
        hold on; plot(Seq2(i).Time, Seq2(i).Radius(:, 2), 'Color', [0.8500, 0.3250, 0.0980], 'LineWidth', 1.2); % Anterior centrosome

        % 3D radius
        plot(Seq2(i).Time, Seq3(i).Radius(:, 1), '--', 'Color', [0, 0.4470, 0.7410], 'LineWidth', 1.2); % Posterior (3D)
        plot(Seq2(i).Time, Seq3(i).Radius(:, 2), '--', 'Color', [0.8500, 0.3250, 0.0980], 'LineWidth', 1.2); % Anterior (3D)
    end
    xlabel({['Time relative to ', syncTimePointStr, ' [seconds]']});
    ylabel('Centrosome radius [\mum]');
    box on; set(gca, 'FontSize', 14, 'LineWidth', 1.5);
    legend('Posterior centrosome', 'Anterior centrosome');
    legend box off;

    % Save the plot
%     saveas(figure(1), 'csRadius');
% end
close all;
cd ..; 
end
