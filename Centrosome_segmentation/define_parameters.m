function define_parameters()
% DEFINE_PARAMETERS Checks for existing parameter file or creates a pop-up menu for input.

% File name to store the parameters
paramFile = 'predefined_params.mat';

% Check if the parameter file exists in the current folder
if isfile(paramFile)
    disp('Parameter file already exists. Loading predefined parameters.');
    % Load variables into the base workspace
    load(paramFile);
else
    % Define default values
    NameString = 'DAM*';
    Camera_pxSize = 6.45; % um
    TimeFrame = 15; % sec
    focal_shift_corr = 0.838;
    Zspacing_factor = 0.5;
    NZSteps = 33;
    ObjMag = 63;
    fig_str = 'on'; % Default 
    syncTimePointStr = 'CytokinesisOnset';  % Default 

    % Create a dialog box for user input
    prompt = {...
        'Start of the folders name (e.g., DAM*):', ...
        'Camera pixel size (µm):', ...
        'Time frame between images (sec):', ...
        'Focal shift correction factor:', ...
        'Z-spacing factor (µm):', ...
        'Number of Z steps:', ...
        'Objective magnification:', ...
        'Do you want to plot the figures? (on/off):', ...
        'Synchronization time point:'};  
    dlgTitle = 'Define Parameters';
    numLines = 1;
    defaultValues = {...
        NameString, ...
        num2str(Camera_pxSize), ...
        num2str(TimeFrame), ...
        num2str(focal_shift_corr), ...
        num2str(Zspacing_factor), ...
        num2str(NZSteps), ...
        num2str(ObjMag), ...
        fig_str, ...
        syncTimePointStr};  

    userInput = inputdlg(prompt, dlgTitle, numLines, defaultValues);

    % If the user cancels, exit the function
    if isempty(userInput)
        error('User canceled input. Parameters not defined.');
    end

    % Assign variables based on user input
    NameString = userInput{1};
    Camera_pxSize = str2double(userInput{2});
    TimeFrame = str2double(userInput{3});
    focal_shift_corr = str2double(userInput{4});
    Zspacing_factor = str2double(userInput{5});
    NZSteps = str2double(userInput{6});
    ObjMag = str2double(userInput{7});
    fig_str = userInput{8};
    syncTimePointStr = userInput{9};  

    % Validate the figure plotting option
    if ~ismember(lower(fig_str), {'on', 'off'})
        error('Invalid input for figure plotting option. Use "on" or "off".');
    end

    % Validate the sync time point input
    validSyncPoints = {'CytokinesisOnset', 'MalePermeabilization', 'ChromosomeDecondensation'};
    if ~ismember(syncTimePointStr, validSyncPoints)
        error('Invalid synchronization time point. Choose from: CytokinesisOnset, MalePermeabilization, ChromosomeDecondensation.');
    end

    % Compute Zspacing
    Zspacing = focal_shift_corr * Zspacing_factor;

    % Save variables to file
    save(paramFile, 'NameString', 'Camera_pxSize', 'TimeFrame', ...
        'focal_shift_corr', 'Zspacing_factor', 'Zspacing', ...
        'NZSteps', 'ObjMag', 'fig_str', 'syncTimePointStr');
    disp('Parameters saved successfully.');
end

% Load variables into the base workspace
assignin('base', 'NameString', NameString);
assignin('base', 'Camera_pxSize', Camera_pxSize);
assignin('base', 'TimeFrame', TimeFrame);
assignin('base', 'focal_shift_corr', focal_shift_corr);
assignin('base', 'Zspacing_factor', Zspacing_factor);
assignin('base', 'Zspacing', Zspacing);
assignin('base', 'NZSteps', NZSteps);
assignin('base', 'ObjMag', ObjMag);
assignin('base', 'fig_str', fig_str);
assignin('base', 'syncTimePointStr', syncTimePointStr);  

% Display the parameters
disp('Current Parameters:');
disp(['NameString: ', NameString]);
disp(['Camera pixel size: ', num2str(Camera_pxSize), ' µm']);
disp(['Time frame: ', num2str(TimeFrame), ' sec']);
disp(['Focal shift correction: ', num2str(focal_shift_corr)]);
disp(['Z-spacing factor: ', num2str(Zspacing_factor), ' µm']);
disp(['Z-spacing: ', num2str(Zspacing), ' µm']);
disp(['Number of Z steps: ', num2str(NZSteps)]);
disp(['Objective magnification: ', num2str(ObjMag)]);
disp(['Figure plotting: ', fig_str]);
disp(['Synchronization time point: ', syncTimePointStr]);
end

