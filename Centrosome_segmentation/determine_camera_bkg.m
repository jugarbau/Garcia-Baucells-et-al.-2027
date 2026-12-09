function [] = determine_camera_bkg(NSequences)

FolderPath = cd;
DirOutput = dir(fullfile(FolderPath, 'Seq*'));
FileNames = {DirOutput.name}';
temp_bkgr_mean = NaN(1, NSequences);
temp_bkgr_over_time = cell(1, NSequences);

for i = 1:NSequences
    disp(['Analyzing camera background from ', FileNames{i}]);

    % Navigate into the sequence folder
    seqFolderPath = fullfile(FolderPath, FileNames{i});
    cd(seqFolderPath);

    resultsDir = fullfile(seqFolderPath, 'Results_background');
    if ~exist(resultsDir, 'dir') % Check if Results_background directory exists
        mkdir(resultsDir); % Create directory if it doesn't exist
    end

    %% Read image stack 
    imagestackdir = dir('GFP*'); % Assuming GFP movie files
    filename = {imagestackdir.name}';
    name = filename{1};

    % Read the TIFF stack using the Tiff class 
    movie = read_tiff(name);

    % Display image and request user input for ROI selection
    imagesc(movie(:,:,1));  axis image;
    title('Click on two corners for the Background ROI!');
    [x_bkgr, y_bkgr] = ginput(2);
    x_bkgr = sort(x_bkgr);
    y_bkgr = sort(y_bkgr);

    % Extract background region of interest (ROI)
    Fx2 = round(x_bkgr(1)):round(x_bkgr(2));
    Fy2 = round(y_bkgr(1)):round(y_bkgr(2));
    bkgr_REF = movie(Fy2, Fx2, 1:end);

    % Compute background over time
    bkgr_over_time = mean(mean(bkgr_REF, 1, 'omitnan'), 2, 'omitnan');
    bkgr_over_time = reshape(bkgr_over_time, 1, size(bkgr_over_time, 3));

    % Plot background signal
    figure(2); hold on;
    title('Click on the figure if happy with the results', 'Color', 'red');
    plot(bkgr_over_time);
    hold off;

    % Calculate the mean background value
    bkgr_mean = mean(bkgr_over_time, 'omitnan');

    % Wait for user input (button click or key press)
    w = waitforbuttonpress;
    if w == 0
        disp('Button click');
    else
        disp('Key press');
    end

    %% Save results
    bkgr.Arguments.movie = FileNames{i};
    bkgr.Arguments.ROIx = Fx2;
    bkgr.Arguments.ROIy = Fy2;
    bkgr.data.background_over_time = bkgr_over_time;
    bkgr.data.mean = bkgr_mean;

    save(fullfile(resultsDir, 'Background_results.mat'), 'bkgr');

    % Go out of the folder and go to the next 
    cd ..

    %% Store background data for final plot
    temp_bkgr_mean(i) = bkgr_mean;
    temp_bkgr_over_time{i} = bkgr_over_time;

    close all;
end

%% Final Plot
figure(3);
hold on;
title('Click on the figure or press a key if happy with the results...', 'Color', 'red');
for i = 1:NSequences
    plot(temp_bkgr_over_time{i});
end
hold off;

% Wait for user input before finishing
w = waitforbuttonpress;
if w == 0
    disp('Mouse click detected.');
else
    disp('Key press detected.');
end
disp('Done!');
end
