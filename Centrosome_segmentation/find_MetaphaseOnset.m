function [folderWithFile] = find_MetaphaseOnset()

    % Define the directory where your folders are located
    baseDir = cd;  

    % Initialize variables to keep track of whether the file was found and in which folder
    foundFlag = 0;
    folderWithFile = '';

    % Iterate through folders
    for folderNum = 1:99  % Assuming you have folders named Sequence01, Sequence02, ..., Sequence99
        % Construct the folder name
        folderName = sprintf('Sequence%02d', folderNum);

        % Check if the folder exists
        if exist(fullfile(baseDir, folderName), 'dir') == 7
            % Check if MetaphaseOnset.txt exists in the folder
            fileExists = exist(fullfile(baseDir, folderName, 'MetaphaseOnset.txt'), 'file');
            
            if fileExists == 2  % File found in the current folder
                foundFlag = 1;
                folderWithFile = folderName;  % Store the folder name where the file was found
            elseif fileExists == 0 && foundFlag == 1
                foundFlag = 2;  % File not found in the current folder but found in a previous folder
            end
        else
            break;  % Exit the loop if the folder doesn't exist
        end
    end

    % Determine the result based on the foundFlag value
    if foundFlag == 0
        result = 0;
        disp("MetaphaseOnset.txt not found in any folder")
    elseif foundFlag == 1
        result = 1; 
        disp("MetaphaseOnset.txt found in the last folder");
    else
        result = 2; 
        disp("MetaphaseOnset.txt found in folder: %s", folderWithFile)
    end
end