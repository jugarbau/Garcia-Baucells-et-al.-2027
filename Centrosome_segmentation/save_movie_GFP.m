function [MovieName] = save_movie_GFP(NZSteps, NameString, MovieIndex)

FolderPath = cd;
DirOutput = dir(strcat(FolderPath,'/', NameString));
FileNames = {DirOutput.name}';
MovieName = FileNames{MovieIndex};
moviePath = fullfile(FolderPath, FileNames{MovieIndex}); 

% Check if movie.mat already exists 
matFilePath = fullfile(moviePath, 'movie.mat');
if exist(matFilePath, 'file')
    variableInfo = who('-file', matFilePath);
    if all(ismember({'Movie_wo_Bkg', 'mean_Movie_wo_Bkg'}, variableInfo))
        disp('Movie already processed. Skipping...');
        return; % Skip if the movie is already processed
    end
end

%% Open .tif file
imagestackdir = dir(fullfile(moviePath, '*.tif'));
% Find the desired GFP movie file
idx_desiredmovie = find(contains({imagestackdir.name}, 'GFP-'), 1);
if isempty(idx_desiredmovie)
    error('No GFP movie found.');
end
filename = fullfile(moviePath, imagestackdir(idx_desiredmovie).name);
filename = regexprep(filename, '(?<=/)\._', ''); 

% Read image information
InfoImage = imfinfo(filename);
mImage = InfoImage(1).Width;
nImage = InfoImage(1).Height; 
NumberImages = numel(InfoImage);
NumberTimePoints = NumberImages / NZSteps;

% Pre-allocate the movie array
Movie = zeros(nImage, mImage, NZSteps, NumberTimePoints, 'uint16');

% Read the TIFF stack into the Movie array (read in chunks)
for i = 1:NumberTimePoints
    frameIndices = (1 + NZSteps * (i - 1)):(NZSteps * i);
    for j = 1:length(frameIndices)
        Movie(:,:,j,i) = imread(filename, 'Index', frameIndices(j));
    end
end

%% Camera background subtraction
% Load background results
bkgrFilePath = fullfile(moviePath, 'Results_background', 'Background_results.mat');
if exist(bkgrFilePath, 'file')
    load(bkgrFilePath, 'bkgr');
else
    error('Background results file not found.');
end

% Subtract the background
Movie_wo_Bkg = Movie - bkgr.data.mean;
mean_Movie_wo_Bkg = squeeze(mean(Movie_wo_Bkg, [1, 2], 'omitnan'));
MaxIntensityProj = squeeze(max(Movie_wo_Bkg,[], 3)); % Maximum intensity projection

% Save the processed movies
save(matFilePath, 'Movie_wo_Bkg', 'mean_Movie_wo_Bkg', 'MaxIntensityProj', 'nImage', 'mImage', '-v7.3');

end
