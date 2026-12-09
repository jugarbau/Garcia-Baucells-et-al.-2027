function[Posterior] = posterior_coordinates(NameString, MovieIndex)

% Locate and go through folders
FolderPath = cd;
DirOutput = dir(strcat(FolderPath,'/', NameString));
FileNames = {DirOutput.name}';
cd(strcat(FolderPath,'/',FileNames{MovieIndex}));

FolderName = strcat(FolderPath,'/',FileNames{MovieIndex});
cd(FolderName);

%% Check for embryo posterior coordinates
cd(FolderName);
if exist([cd(FolderName),'/PosteriorCoordinates.txt'], 'file') == 2
    Coordinates = textread([FolderName, '/', '/PosteriorCoordinates.txt'],'%s',12);
    Posterior(1) = str2num(Coordinates{2});
    Posterior(2) = str2num(Coordinates{3}); 
    disp('Posterior coordinates detected.')
    cd .. 
else
    % If the file doesn't exist, load the movie and get the posterior manually
    load('movie.mat', 'MaxIntensityProj'); 
    disp('Movie loaded')
    NTimePoints = size(MaxIntensityProj,3);

    imagesc(MaxIntensityProj(:,:,NTimePoints-2))
    axis image
    hold on
    title('\color{red}Click on Posterior');
    [XXX, YYY] = ginput(1);
    Posterior = [XXX(1) YYY(1)]; % Get the coordinates for Posterior point
    fileID = fopen('PosteriorCoordinates.txt','wt+');
    % Write Posterior, a new line, and then two numbers
    fprintf(fileID, sprintf('Posterior \n %f %f', Posterior));
    cd .. 
end
for folderNum = 1:99  % Assuming you have folders named Sequence01, Sequence02, ..., Sequence99
    % Construct the folder name
    folderName = sprintf('Sequence%02d', folderNum);
    
    % Check if the folder exists
    if exist(fullfile(FolderPath, folderName), 'dir') == 7
        % Check if PosteriorCoordinates.txt exists in the current folder
        if exist(fullfile(FolderPath, folderName, 'PosteriorCoordinates.txt'), 'file') ~= 2
            % Change to the folder
            cd(fullfile(FolderPath, folderName));
            
            % Save the PosteriorCoordinates.txt file in the current folder
            fileID = fopen('PosteriorCoordinates.txt', 'wt+');
            % Write Posterior, a new line, and then two numbers
            fprintf(fileID, sprintf('Posterior \n %f %f', Posterior));
            fclose(fileID);
        end
    else
        break;  % Exit the loop if the folder doesn't exist
    end
end

cd(FolderPath);
close all;
end 
