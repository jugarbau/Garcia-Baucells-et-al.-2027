% This script analyzes centrosome segmentation across a dataset of embryo movies.
% It first checks for a precomputed results file (.mat) and, if not found, runs
% 'processCentrosomeImages' to process the centrosome images, using 'syncTimePoint' as
% the timepoint reference. Results from multiple embryos are then aligned into a
% synchronized time matrix, the variables are sorted, and the average centrosome signal
% is calculated. The analysis can either retain the individual signal values or use the
% averaged signals, and the results are saved to a MATLAB file (.mat).
%
% Author: Julia Garcia Baucells, 2021
% close all
clearvars -except l1 l2 
clear 
clc

%% Define parameters
define_parameters();
pxSize = Camera_pxSize/ObjMag; 
% pxSize = 1/7.5; % Metadata 

% Locate and go through folders
FolderPath = cd; % Assume current folder contains dataset folders
DirOutput = dir(strcat(FolderPath,'/', NameString));
FileNames = {DirOutput.name}';
NumberMovies = numel(FileNames);

%% Load or process centrosome data
% Precomputed results file
matFile = sprintf('centrosome_analysis_%s.mat', syncTimePointStr);

if isfile(matFile)
    load(matFile)
else
    % Process each movie in the dataset
    Seq2 = cell(1, NumberMovies);
    Seq3 = cell(1, NumberMovies);
    NSequences = zeros(1, NumberMovies);

    for i = 1:NumberMovies
        [Seq2{i}, Seq3{i}, NSequences(i)] = processCentrosomeImages(NameString, i, pxSize, NZSteps, Zspacing, syncTimePointStr, fig_str);
    end
    % Save the analysis results to a .mat file
    save(matFile, 'Seq2', 'Seq3', 'NSequences');
end

%% Read data and setup synchronized matrix
maxNSeqs = max(NSequences);
Movie_l = nan(NumberMovies, maxNSeqs);
Synchr = nan(NumberMovies, maxNSeqs);
for i = 1:NumberMovies
    for j = 1:NSequences(i)
        temp = Seq2{1,i}(j).Time;
        Movie_l(i,j) = length(temp);
        answer = find(~temp);
        if isempty(answer)
            Synchr(i,j) = NaN;
        else
            Synchr(i,j) = answer;
        end
    end
end
clear temp

% For embryos that have more than 1 sequence - What's the time gap between
% movies?
beginnings = nan(NumberMovies, maxNSeqs);
endings = nan(NumberMovies, maxNSeqs);

for i = 1:NumberMovies
    if NSequences(i) > 1
        % Beginings and endings
        for j = 1:NSequences(i)
            temp = Seq2{1,i}(j).Time;
            beginnings(i,j) = temp(1);
            endings(i,j) = temp(end);
        end
        % Eliminate cols from matrix - just mind the gaps!
        endings(i, NSequences(i)) = NaN;
    end
end

% Eliminate cols from matrix - just mind the gaps!
beginnings(:,1) = [];
endings(:,end) = [];
Gaps = beginnings - endings; % in sec
GapFrames = round(Gaps/TimeFrame);

% Calculate the 'total' max matrix length
maxl = max(sum(Movie_l,2,'omitnan') + sum(GapFrames,2,'omitnan'));
lia = ismember(sum(Movie_l,2,'omitnan') + sum(GapFrames,2,'omitnan'),maxl);
idx = find(lia);

% Left
left_l_temp = nan(1,NumberMovies);
for i = 1:NumberMovies
    A = ~isnan(Synchr(i,:));
    B = find(~isnan(Synchr(i,:)), 1, 'first'); % Index of non-NaN value = actual reference sequence
    left_l_temp(i) = sum(Movie_l(i,1:B-1),'omitnan') + sum(GapFrames(i,1:B-1), 2,'omitnan') + Synchr(i,B);
end
left_l = max(left_l_temp);

% Right
right_l_temp = nan(1,NumberMovies);
for i = 1:NumberMovies
    A = ~isnan(Synchr(i,:));
    B = find(~isnan(Synchr(i,:)), 1, 'first'); % Index of non-NaN value = actual reference sequence
    right_l_temp(i) = sum(Movie_l(i,B:end),'omitnan') + sum(GapFrames(i,B:end),2,'omitnan') - Synchr(i,B);
end
right_l = max(right_l_temp);
l = right_l + left_l;
Time_linear = ((1:l)-left_l) * TimeFrame; % Approximation

%% Synchronized matrix
for i = 1:NumberMovies
    A = ~isnan(Synchr(i,:));
    B = find(A, 1, 'last'); % Index last non nan value
    bis = B-1;
    von = B;

    % Negative values after synchr frame
    for j = von:NSequences(i)-1
        Synchr(i,j+1) = -(sum(GapFrames(i,von:j),'omitnan')+sum(Movie_l(i,von:j),'omitnan') - Synchr(i,B));
    end

    if B > 1
        % Positive values until synchr frame
        for j = 1:B-1
            Synchr(i,j) = sum(GapFrames(i,j:bis),'omitnan')+sum(Movie_l(i,j:bis),'omitnan') + Synchr(i,B);
        end
    end
end

%% Reading variables
% Pre-allocate variables
SumIntensityP = nan(NumberMovies, l);
SumIntensityA = nan(NumberMovies, l);
RadiusP = nan(NumberMovies, l);
RadiusA = nan(NumberMovies, l);
RadiusRProfileP = nan(NumberMovies, l);
RadiusRProfileA = nan(NumberMovies, l);
MeanIntensityP = nan(NumberMovies, l);
MeanIntensityA = nan(NumberMovies, l);
ItotalP = nan(NumberMovies, l);
ItotalA = nan(NumberMovies, l);
VolumeSphereP = nan(NumberMovies, l);
VolumeSphereA = nan(NumberMovies, l);
EmbryoBkgP = nan(NumberMovies, l);
EmbryoBkgA = nan(NumberMovies, l);
AspectRatioP = nan(NumberMovies, l);
AspectRatioA = nan(NumberMovies, l);
CircularityP = nan(NumberMovies, l);
CircularityA = nan(NumberMovies, l);
Cir_perfectP = nan(NumberMovies, l);
Cir_perfectA = nan(NumberMovies, l);
MaskAreaP = nan(NumberMovies, l);
MaskAreaA = nan(NumberMovies, l);
SynchrTime = nan(NumberMovies, l);

centrosomesDistance = nan(NumberMovies, l);
centrosomesAPAngle = nan(NumberMovies, l);
centrosomePToAPAngle = nan(NumberMovies, l);
centrosomeAToAPAngle = nan(NumberMovies, l);
centrosomePToSpindleAngle = nan(NumberMovies, l);
centrosomeAToSpindleAngle = nan(NumberMovies, l);
centrosomePToAPDist = nan(NumberMovies, l);
centrosomeAToAPDist = nan(NumberMovies, l);
centrosomePDistToCortex = nan(NumberMovies, l);
centrosomeADistToCortex = nan(NumberMovies, l);
PlaneDistanceA = nan(NumberMovies, l);
PlaneDistanceP = nan(NumberMovies, l);

MeanIntensityP_3D = nan(NumberMovies, l);
MeanIntensityA_3D = nan(NumberMovies, l);
SumIntensityP_3D = nan(NumberMovies, l);
SumIntensityA_3D = nan(NumberMovies, l);
VolumeP_3D = nan(NumberMovies, l);
VolumeA_3D = nan(NumberMovies, l);
RadiusP_3D = nan(NumberMovies, l);
RadiusA_3D = nan(NumberMovies, l); 

MeanIntensityMax = nan(NumberMovies, l); 
MeanIntensityMin = nan(NumberMovies, l); 

for i = 1:NumberMovies
    for j = 1:NSequences(i)
        for z = 1:Movie_l(i,j)
            i_start = left_l - Synchr(i,j) + 1;
            seq = i_start:Movie_l(i,j)+i_start-1;
            SumIntensityP(i,seq(z)) = Seq2{1,i}(j).SumIntensity(z,1).';
            SumIntensityA(i,seq(z)) = Seq2{1,i}(j).SumIntensity(z,2).';
            RadiusP(i,seq(z)) = Seq2{1,i}(j).Radius(z,1).';
            RadiusA(i,seq(z)) = Seq2{1,i}(j).Radius(z,2).';
            RadiusRProfileP(i,seq(z)) = Seq2{1,i}(j).RadiusRProfile(z,1).';
            RadiusRProfileA(i,seq(z)) = Seq2{1,i}(j).RadiusRProfile(z,2).';
            MeanIntensityP(i,seq(z)) = Seq2{1,i}(j).MeanIntensity(z,1).';
            MeanIntensityA(i,seq(z)) = Seq2{1,i}(j).MeanIntensity(z,2).';
            ItotalP(i,seq(z)) = Seq2{1,i}(j).Itotal(z,1).';
            ItotalA(i,seq(z)) = Seq2{1,i}(j).Itotal(z,2).';
            VolumeSphereP(i,seq(z)) = Seq2{1,i}(j).VolumeSphere(z,1).';
            VolumeSphereA(i,seq(z)) = Seq2{1,i}(j).VolumeSphere(z,2).';
            EmbryoBkgP(i,seq(z)) = Seq2{1,i}(j).MeanEmbryoBkg(z,1).';
            EmbryoBkgA(i,seq(z)) = Seq2{1,i}(j).MeanEmbryoBkg(z,2).';
            AspectRatioP(i,seq(z)) = Seq2{1,i}(j).AspectRatio(z,1).';
            AspectRatioA(i,seq(z)) = Seq2{1,i}(j).AspectRatio(z,2).';
            CircularityP(i,seq(z)) = Seq2{1,i}(j).Circularity(z,1).';
            CircularityA(i,seq(z)) = Seq2{1,i}(j).Circularity(z,2).';
            Cir_perfectP(i,seq(z)) = Seq2{1,i}(j).Cir_perfect(z,1).';
            Cir_perfectA(i,seq(z)) = Seq2{1,i}(j).Cir_perfect(z,2).';
            MaskAreaP(i,seq(z)) = Seq2{1,i}(j).MaskArea(z,1).';
            MaskAreaA(i,seq(z)) = Seq2{1,i}(j).MaskArea(z,2).';
            SynchrTime(i,seq(z)) = Seq2{1,i}(j).Time(z).';

            PlaneDistanceP(i,seq(z)) = Seq2{1,i}(j).PlaneDistance(z,1).';
            PlaneDistanceA(i,seq(z)) = Seq2{1,i}(j).PlaneDistance(z,2).';
            centrosomesDistance(i,seq(z)) = Seq2{1,i}(j).centrosomesDistance(z).';
            centrosomesAPAngle(i,seq(z)) = Seq2{1,i}(j).centrosomesAPAngle(z).';
            centrosomePToAPAngle(i,seq(z)) = Seq2{1,i}(j).centrosomeToAPAngle(z,1).';
            centrosomeAToAPAngle(i,seq(z)) = Seq2{1,i}(j).centrosomeToAPAngle(z,2).';
            centrosomePToSpindleAngle(i,seq(z)) = Seq2{1,i}(j).centrosomeToSpindleAngle(z,1).';
            centrosomeAToSpindleAngle(i,seq(z)) = Seq2{1,i}(j).centrosomeToSpindleAngle(z,2).';
            centrosomePToAPDist(i,seq(z)) = Seq2{1,i}(j).centrosomeToAPDistance(z,1).';
            centrosomeAToAPDist(i,seq(z)) = Seq2{1,i}(j).centrosomeToAPDistance(z,2).';
            centrosomePDistToCortex(i,seq(z)) = Seq2{1,i}(j).centrosomeDistToCortex(z,1).';
            centrosomeADistToCortex(i,seq(z)) = Seq2{1,i}(j).centrosomeDistToCortex(z,2).';

            MeanIntensityP_3D(i,seq(z)) = Seq3{1,i}(j).MeanIntensity(z,1).';
            MeanIntensityA_3D(i,seq(z)) = Seq3{1,i}(j).MeanIntensity(z,2).';
            SumIntensityP_3D(i,seq(z)) = Seq3{1,i}(j).SumIntensity(z,1).';
            SumIntensityA_3D(i,seq(z)) = Seq3{1,i}(j).SumIntensity(z,2).';
            VolumeP_3D(i,seq(z)) = Seq3{1,i}(j).Volume(z,1).';
            VolumeA_3D(i,seq(z)) = Seq3{1,i}(j).Volume(z,2).';
            RadiusP_3D(i,seq(z)) = Seq3{1,i}(j).Radius(z,1).';
            RadiusA_3D(i,seq(z)) = Seq3{1,i}(j).Radius(z,2).';

            % Extract mean intensity values
            intensityP = Seq2{1,i}(j).MeanIntensity(z,1);
            intensityA = Seq2{1,i}(j).MeanIntensity(z,2);

            % Assign the max and min values
            MeanIntensityMax(i, seq(z)) = max(intensityP, intensityA);
            MeanIntensityMin(i, seq(z)) = min(intensityP, intensityA);
        end
    end
end

Estimated_SumIntensityP_2D = VolumeSphereP .* ((RadiusP + 0.3) ./ RadiusP).^3 .* MeanIntensityP;
Estimated_SumIntensityA_2D = VolumeSphereA .* ((RadiusA + 0.3) ./ RadiusA).^3 .* MeanIntensityA;
CircularityP_corr = CircularityP./Cir_perfectP;
CircularityA_corr = CircularityA./Cir_perfectA;
corr_factorP = ((RadiusP_3D - 0.3) ./ RadiusP_3D).^3; 
corr_factorA = ((RadiusA_3D - 0.3) ./ RadiusA_3D).^3; 

%% Number of exposures
% Number of exposures (approx.) - I consider that the last z-stack is always
% completed (midplane necessary)
NExposures = nan(NumberMovies, l);
for i = 1:NumberMovies
    for j = 1:NSequences(i)
        for z = 1:Movie_l(i,j)
            i_start = left_l - Synchr(i,j) + 1;
            seq = i_start:Movie_l(i,j)+i_start-1;
            NExposures(i,seq(z)) = 1; % Ones where there was a datapoint (exposure) even if later on value converted to NaN!
        end
    end
end

% %% Mean intensity correction
% prompt = 'Do you need to apply a correction? (yes/no): ';
% userInput = input(prompt, 's');
%
% if strcmpi(userInput, 'yes')
%     indicesStr = input('Enter the indices for correction (comma-separated): ', 's');
%     correctionIndices = str2num(indicesStr);
%     MeanIntensityP(correctionIndices,:) = MeanIntensityP(correctionIndices,:).*0.753250000000000;
%     MeanIntensityA(correctionIndices,:) = MeanIntensityA(correctionIndices,:).*0.753250000000000;
% end

%% Mean between A and P centrosomes
Radius = (RadiusP + RadiusA)/2;
RadiusRProfile = (RadiusRProfileP + RadiusRProfileA)/2;
MaskArea = (MaskAreaP + MaskAreaA)/2;
VolumeSphere = (VolumeSphereP + VolumeSphereA)/2;
VolumeSphere_corr = (VolumeSphereP .*((RadiusP + 0.3) ./ RadiusP).^3 + VolumeSphereA .* ((RadiusA + 0.3) ./ RadiusA).^3)/2;
Volume_3D = (VolumeP_3D + VolumeA_3D)/2;  
Volume_3D_corr = (VolumeP_3D .* corr_factorP + VolumeA_3D .* corr_factorA)/2;  
MeanIntensity = (MeanIntensityP + MeanIntensityA)/2;
SumIntensity = (SumIntensityP + SumIntensityA)/2; 
AspectRatio = (AspectRatioP + AspectRatioA)/2;
Estimated_SumIntensity_2D = (Estimated_SumIntensityP_2D + Estimated_SumIntensityA_2D)/2;
VolumetricIntensity_3D_corr = (VolumeP_3D .* corr_factorP .* MeanIntensityP + VolumeA_3D .* corr_factorA .* MeanIntensityA)/2;
MeanIntensity_3D = (MeanIntensityP_3D + MeanIntensityA_3D)/2; 
SumIntensity_3D = (SumIntensityP_3D + SumIntensityA_3D)/2; 
Circularity = (CircularityP_corr + CircularityA_corr)/2;
EmbryoBkg = (EmbryoBkgP + EmbryoBkgA)/2;
resultFile = sprintf('mean_var_results_%s.mat', syncTimePointStr);
% save(resultFile, 'Radius', 'RadiusRProfile', 'MaskArea', 'MeanIntensity', 'SumIntensity', 'AspectRatio', 'VolumeSphere_corr', ...
% 'centrosomesDistance', 'Volume_3D', 'Volume_3D_corr', 'VolumetricIntensity_3D_corr', 'MeanIntensity_3D', 'SumIntensity_3D', 'EmbryoBkg', 'Time_linear')
