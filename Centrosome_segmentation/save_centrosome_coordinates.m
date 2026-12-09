function save_centrosome_coordinates(NameString, MovieIndex, syncTimePointStr)

% Locate and go through folders
FolderPath = cd;
DirOutput = dir(strcat(FolderPath,'/', NameString));
FileNames = {DirOutput.name}';
FolderName = strcat(FolderPath,'/',FileNames{MovieIndex});
cd(FolderName);

% Check if the file exists
if exist([cd(FolderName),'/Centrosome_coordinates'], 'file') == 7
else
    mkdir('Centrosome_coordinates');
    disp('Centrosome_coordinates folder created.')
end

matFilePath = strcat(FolderName,'/Centrosome_coordinates/Centrosome_coordinates.mat');
if isfile(matFilePath)
    outcome = 1;
else
    outcome = 0;
end
% outcome = dirsize(strcat(FolderName,'/','Centrosome_coordinates')); % check if dir is full or empty

if outcome == 0 % Centrosome_coordinates is empty

    % Load movie
    load('movie.mat', 'MaxIntensityProj')
    load('bleach_corr_factor.mat', 'corr_factor')

    % Photobleaching correction
    NTimePoints = size(MaxIntensityProj,3);
    MaxIntensityProjcorr = nan(size(MaxIntensityProj,1), size(MaxIntensityProj,2), NTimePoints);
    for m = 1:NTimePoints
        MaxIntensityProjcorr(:,:,m) = MaxIntensityProj(:,:,m).*corr_factor(:,m);
    end
    MaxIntensityProjTime = max(MaxIntensityProjcorr, [], 3, 'omitnan'); % Maximum intensity projection reduced over time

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
                maxAdditional = 10; % 16
            else
                error('Invalid syncTimePointStr value.');
            end
            FinalPoint = syncTimePoint + maxAdditional;
            if FinalPoint < NTimePoints
                NTimePoints = FinalPoint; % Cap NTimePoints for long sequences
            end
        end
    end

    counter = 1;
    C = {'Time point', 'x coordinates centrosomes', 'y coordinates centrosomes'};

    %% Prompt user to draw ROI over all centrosomes
    close all;
    roiwindow = CROIEditor_CE(MaxIntensityProjTime);
    waitfor(roiwindow, 'roi');
    if ~isvalid(roiwindow)
        disp('You closed ROI window without applying ROI.');
        return
    end
    [~, labels, ~] = roiwindow.getROIData;
    delete(roiwindow);

    % Extract mask over centrosomes from ROI
    EmbryoMask = (labels >= 1);

    %% Define centrosome coordinates for each time point
    for i = 1:NTimePoints
        I = MaxIntensityProjcorr(:,:,i);
        searchArea = EmbryoMask .* I;

        % Apply Gaussian filter to smooth the image
        h_size = 3;
        h_sigma = 1;
        h = fspecial('gaussian', h_size, h_sigma);
        Ifilt = imfilter(searchArea, h, 'replicate');

        % Threshold the filtered image
        Ifilt_no_zeros = nonzeros(Ifilt); % Non-zero values within the ROI
        Grays_no_zeros = mat2gray(Ifilt_no_zeros); % Normalize to [0, 1]
        level = graythresh(Grays_no_zeros); % Determine threshold using Otsu's method
        Grays = mat2gray(Ifilt); % Grayscale matrix
        It_mask = imbinarize(Grays, level);
        % figure; imagesc(It_mask); axis image
        Stats = regionprops(It_mask, "Area", "Centroid");
        [~, ind] = sort([Stats.Area], 'descend'); % Sort by area
        Stats = Stats(ind);

        % Check for valid number of centrosomes and manually define coordinates if necessary
        if isempty(Stats) || numel(Stats) > 2 || numel(Stats) < 2 || Stats(1).Area > 2000
            % Manual fallback: user clicks to define centrosomes
            maxAllowablePoints = 5;
            close all; figure(1);
            imagesc(I); axis image; hold on; caxis([0 1000]); 
            title(sprintf('LEFT CLICK UP TO %d POINTS.\nRIGHT CLICK WHEN DONE.', maxAllowablePoints));
            numPointsClicked = 0;
            disp(['Current value of i: ', num2str(i)]);

            while numPointsClicked < maxAllowablePoints
                numPointsClicked = numPointsClicked + 1;
                [start_x(numPointsClicked), start_y(numPointsClicked), button] = ginput(1);
                plot(start_x(numPointsClicked), start_y(numPointsClicked), 'r+', 'MarkerSize', 15);
                if button == 3 % Right click to finish
                    break;
                end
            end
            hold off;

            % Remove extra point added by the loop termination
            start_x(end) = [];
            start_y(end) = [];
        else
            % Automatically retrieve coordinates from region properties
            csCoord = cat(1, Stats.Centroid);

            % Plot the detected coordinates for verification
            imagesc(I); hold on; axis image;
            plot(csCoord(:, 1), csCoord(:, 2), 'r+', 'MarkerSize', 15);
            pause(1.5);
            hold off; close();

            % Assign coordinates
            start_x = csCoord(:, 1);
            start_y = csCoord(:, 2);
        end

        %% Save x, y coordinates into the cell array
        C{1 + counter, 1} = i;             % Time point
        C{1 + counter, 2} = {start_x};     % X coordinates
        C{1 + counter, 3} = {start_y};     % Y coordinates
        counter = counter + 1;
    end

    %% Save centrosome coordinates to file
    cd(fullfile(FolderName, 'Centrosome_coordinates'));
    save('Centrosome_coordinates', 'C');
    disp('Centrosome coordinates saved.');
else
    cd(fullfile(FolderName, 'Centrosome_coordinates'));
end

cd(FolderPath);
close all;
end
