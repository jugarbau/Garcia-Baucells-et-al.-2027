function [syncTimePoint] = save_metadata(NameString, MovieIndex, syncTimePointStr)

% Get current directory and locate target folder
FolderPath = cd;
DirOutput = dir(fullfile(FolderPath, NameString));
FileNames = {DirOutput.name}';
cd(fullfile(FolderPath, FileNames{MovieIndex}));

% Initialize syncTimePoint
syncTimePoint = NaN;

% Check if the timestamps file already exists
timestampsFile = 'timestamps.mat';
if isfile(timestampsFile)
    % Just read the syncTimepoint
    txtfiles = dir('*.txt');
    Ntxtfiles = length(txtfiles);
    for k = 1:Ntxtfiles
        filename = txtfiles(k).name;
        if contains(filename, syncTimePointStr)
            % Read synchronization time point
            fileID = fopen(filename, 'r');
            syncTimePoint = fscanf(fileID, '%d');
            fclose(fileID);
        end
    end

else
    % Otherwise, proceed to read metadata and timestamp information
    allfiles = dir('*.txt');
    txtfiles = allfiles(~startsWith({allfiles.name}, '._'));
    Ntxtfiles = length(txtfiles);

    % Read files and gather relevant data
    Metadata = '';
    Timestamps = [];
    for k = 1:Ntxtfiles
        filename = txtfiles(k).name;
        if contains(filename, 'Original')
            Metadata = fileread(filename); % Read metadata
        elseif contains(filename, 'timestamps')
            Timestamps = readtable(filename);
            Timestamps = table2array(Timestamps(:,3)); % Extract time information
        elseif contains(filename, syncTimePointStr)
            % Read synchronization time point
            fileID = fopen(filename, 'r');
            syncTimePoint = fscanf(fileID, '%d');
            fclose(fileID);
        end
    end

    % If metadata is found, extract start time and compute timestamps
    if ~isempty(Metadata) && ~isempty(Timestamps)
        lines = regexp(Metadata, '\r\n|\r|\n', 'split'); % Split into lines
        expression = 'StartTime1';
        idx = contains(lines, expression);
        if any(idx)
            DateString = extractAfter(lines{idx}, expression);
            StartTime = datetime(DateString, 'InputFormat', 'yyyyMMdd HH:mm:ss.SSS');
            Sec = seconds(Timestamps);
            TimestampsNew = Sec + StartTime;
            save(timestampsFile, 'TimestampsNew'); % Save computed timestamps
        else
            warning('StartTime1 not found in metadata.');
        end
    end
end

cd(FolderPath); % Return to the original directory
end
