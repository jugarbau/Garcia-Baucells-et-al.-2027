function save_embryo_bkg_coordinates(NameString, MovieIndex, syncTimePointStr)

% Locate and go through folders
FolderPath = cd;
DirOutput = dir(strcat(FolderPath,'/', NameString));
FileNames = {DirOutput.name}';
cd(strcat(FolderPath,'/',FileNames{MovieIndex}));

FolderName = strcat(FolderPath,'/',FileNames{MovieIndex});
cd(FolderName);

% Check if the file exists
if isfile([cd(FolderName),'/Centrosome_coordinates/Embryo_background.mat']) == 1
else

    % Load movie
    load('movie.mat', 'MaxIntensityProj')
    MaxIntensityProjTime = max(MaxIntensityProj, [], 3, 'omitnan'); % Maximum intensity projection reduced over time
    NTimePoints = size(MaxIntensityProj, 3);

    txtfiles = dir('*.txt');
    Ntxtfiles = length(txtfiles);
    for k = 1:Ntxtfiles
        filename = txtfiles(k).name;
        if contains(filename, syncTimePointStr)
            % Read synchronization time point
            fileID = fopen(filename, 'r');
            syncTimePoint = fscanf(fileID, '%d');
            fclose(fileID);
            % Set maxAdditional based on the syncTimePointStr value
            if strcmp(syncTimePointStr, 'MalePermeabilization')
                maxAdditional = 50;
            elseif strcmp(syncTimePointStr, 'CytokinesisOnset') || strcmp(syncTimePointStr, 'ChromosomeDecondensation')
                maxAdditional = 16;
            else
                error('Invalid syncTimePointStr value.');
            end
            FinalPoint = syncTimePoint + maxAdditional;
            if FinalPoint < NTimePoints
                NTimePoints = FinalPoint; % Cap NTimePoints for long sequences
            end
        end
    end

    % Define embryo background coordinates (same across all frames)
    imagesc(MaxIntensityProjTime); caxis([0 400]); axis image; hold on
    title('\color{red}LEFT CLICK EMBRYO BACKGROUND AWAY FROM CENTROSOMES');
    [B1,B2] = ginput(1);
    plot(B1, B2,'r+', 'MarkerSize', 15);
    pause(0.5)
    hold off

    E = {'Timepoint', 'Embryo background (x,y)'};
    for j = 1:NTimePoints
        E{1+j,1} = j;
        E{1+j,2} = [B1,B2];
    end

    cd(strcat(FolderName,'/','Centrosome_coordinates'));
    save('Embryo_background', 'E');
    disp('Embryo background coordinates saved.');
end

cd(FolderPath);
close all;
end
