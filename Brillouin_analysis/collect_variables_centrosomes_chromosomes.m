% Walks <path>/<date folder>/<sample folder>, and for every sample folder
% that contains a variables.mat file computes centrosome and overlap areas,
% mean/std Brillouin shift for centrosomes, chromosomes and cytoplasm, and
% mean centrosome fluorescence intensity. Samples are categorised by cell
% cycle stage:
%   - date folders <= 230222 (year <= 2023): pro / meta / ana / telo
%   - date folders >= 240419 (year >= 2024): pro_one / pro_two /
%                                             meta_one / meta_two /
%                                             ana_one / ana_two
% Results are appended to a single structure that is saved as 
% Celegans_all_samples.mat.
% Author: Julia Garcia Baucells, 2024

close all
clear
clc

path = '/Users/julia/Desktop/Julia - C.elegans paper/TIFF';
addpath('internal functions');

%% Output structure
categorizedData = struct('pro', [], 'meta', [], 'ana', [], 'telo', [], ...
    'pro_one', [], 'pro_two', [], ...
    'meta_one', [], 'meta_two', [], ...
    'ana_one', [], 'ana_two', []);

%% Walk date folders
rootDir  = dir(path);
dateIdx  = find([rootDir.isdir] & ~ismember({rootDir.name}, {'.','..'}));
dateDirs = {rootDir(dateIdx).name};

fprintf('Date folders: %d\n\n', numel(dateDirs));

nProcessed = 0;

for d = 1:numel(dateDirs)
    dateFolder = dateDirs{d};
    datePath   = fullfile(path, dateFolder);

    %% Walk sample folders
    dateDir    = dir(datePath);
    sampleIdx  = find([dateDir.isdir] & ~ismember({dateDir.name}, {'.','..'}));
    sampleDirs = {dateDir(sampleIdx).name};

    % Determine 2024+ scheme from the YYMMDD prefix of the date folder
    if isempty(regexp(dateFolder, '^\d{6}', 'once'))
        fprintf('--- %s : not a dated folder, skipping ---\n', dateFolder);
        continue;
    end
    datePrefix = dateFolder(1:6);
    is2024Plus = str2double(datePrefix) >= 240419;

    for s = 1:numel(sampleDirs)
        sampleName = sampleDirs{s};
        samplePath = fullfile(datePath, sampleName);
        cd(samplePath);

        if ~isfile('variables.mat')
            continue;
        end

        load('variables.mat')
        nProcessed = nProcessed + 1;
        fprintf('  [%d] %s\n', nProcessed, sampleName);

        %% Centrosome area & radius (before mask)
        Itb_cs_before = logical(before_CentrosomeMask); % Centrosome mask (before scan)
        Itb_cs_before = imfill(Itb_cs_before, 'holes');
        Itb_cs_before = imclearborder(Itb_cs_before);
        Stats1 = regionprops(Itb_cs_before, {'Area', 'Centroid', 'EquivDiameter', 'PixelList'});
        Stats1 = Stats1([Stats1.Area] >= 8);

        cs_area   = nan(1,2);
        cs_radius = nan(1,2);

        % If there are any remaining objects, sort by area and select the largest and second largest
        if ~isempty(Stats1)
            [~, ind1] = sort([Stats1.Area], 'descend');
            Stats1 = Stats1(ind1);

            % Select the largest object
            largest_centrosome = Stats1(1);
            cs_area(1)   = largest_centrosome.Area * pxSize^2;
            cs_radius(1) = (largest_centrosome.EquivDiameter/2) * pxSize;
            
            % Select the second largest object if it exists and is larger than 8 pixels
            if length(Stats1) > 1
                second_largest_centrosome = Stats1(2);
                cs_area(2)   = second_largest_centrosome.Area * pxSize^2;
                cs_radius(2) = (second_largest_centrosome.EquivDiameter/2) * pxSize;
            end
        end

        %% Overlapping centrosome mask
        % Centrosome overlapping area between the before and after confocal scans
        Itb_cs_ovlp = logical(Cs_ovlp_excl); % centrosome mask (overlap)
        Stats2 = regionprops(Itb_cs_ovlp, {'Area', 'Centroid', 'EquivDiameter', 'PixelIdxList', 'PixelList'});
        Stats2 = Stats2([Stats2.Area] >= 4); % Filter out objects with area less than 4 pixels

        cs_ovlp_area         = nan(1,2);
        cs_ovlp_radius       = nan(1,2);
        MeanCsShift          = nan(1,2);
        StdCsShift           = nan(1,2);
        before_CentrosomeI_mean = nan(1,2);

        if ~isempty(Stats2)
            [~, ind2] = sort([Stats2.Area], 'descend');
            Stats2 = Stats2(ind2);

            largest_ovlp = Stats2(1);
            cs_ovlp_area(1)   = largest_ovlp.Area * pxSize^2;
            cs_ovlp_radius(1) = (largest_ovlp.EquivDiameter/2) * pxSize;

            if length(Stats2) > 1 && ~isnan(cs_area(2))
                second_largest_ovlp = Stats2(2);
                cs_ovlp_area(2)   = second_largest_ovlp.Area * pxSize^2;
                cs_ovlp_radius(2) = (second_largest_ovlp.EquivDiameter/2) * pxSize;

                CsShift = nan(size(CentrosomeShift,1), size(CentrosomeShift,2), 2);

                for cs = 1:2 % max 2 centrosomes per image
                    CsShift_temp = CentrosomeShift;
                    del = ismember(1:2, cs);
                    delind = find(~del);
                    if ~isempty(delind)
                        for q = 1:length(delind)
                            CsShift_temp(Stats2(delind(q)).PixelIdxList) = 0;
                        end
                    end
                    CsShift_temp(CsShift_temp == 0) = NaN;
                    CsShift(:,:,cs)  = CsShift_temp;
                    CsShift1         = CsShift_temp(:);
                    MeanCsShift(cs)  = mean(CsShift1, 'omitnan');
                    StdCsShift(cs)   = std(CsShift1,  'omitnan');

                    before_CentrosomeI_temp = before_CentrosomeI .* Itb_cs_before;
                    before_CentrosomeI_temp(before_CentrosomeI_temp == 0) = NaN;
                    before_CentrosomeI(:,:,cs) = before_CentrosomeI_temp;
                    before_CentrosomeI_mean(cs) = mean(before_CentrosomeI_temp(:), 'omitnan');
                end
            else
                % Centrosome shift
                CsShift_temp = CentrosomeShift;
                CsShift_temp(CsShift_temp == 0) = NaN;
                CsShift   = CsShift_temp;
                CsShift1  = CsShift_temp(:);
                MeanCsShift(1) = mean(CsShift1, 'omitnan');
                StdCsShift(1)  = std(CsShift1,  'omitnan');
                
                % Mean intensity before scan
                before_CentrosomeI_temp = before_CentrosomeI .* Itb_cs_before;
                before_CentrosomeI_temp(before_CentrosomeI_temp == 0) = NaN;
                before_CentrosomeI = before_CentrosomeI_temp;
                before_CentrosomeI_mean(1) = mean(before_CentrosomeI_temp(:), 'omitnan');
            end
        end

        %% Cytoplasm background area
        Itb_cytopl = logical(CytoplMask);
        Stats3 = regionprops(Itb_cytopl, {'Area'});
        cytopl_sum_area_px = 0;
        for k = 1:length(Stats3)
            cytopl_sum_area_px = cytopl_sum_area_px + Stats3(k).Area;
        end
        cytopl_sum_area = cytopl_sum_area_px * pxSize^2;

        %% Chromosome shift
        ChrShift_temp = ChromosomeShift;
        ChrShift_temp(ChrShift_temp == 0) = NaN;
        ChrShift  = ChrShift_temp;
        ChrShift1 = ChrShift_temp(:);
        MeanChrShift = mean(ChrShift1, 'omitnan');
        StdChrShift  = std(ChrShift1,  'omitnan');

        %% Cytoplasm shift
        CytoplShift_temp = CytoplShift;
        CytoplShift_temp(CytoplShift_temp == 0) = NaN;
        CytoplasmShift = CytoplShift_temp;
        CytoplShift1   = CytoplShift_temp(:);
        MeanCytoplShift = mean(CytoplShift1, 'omitnan');
        StdCytoplShift  = std(CytoplShift1,  'omitnan');

        %% Category
        % Classify data based on cell cycle & stage
        category = categorizeSample(sampleName, is2024Plus);

        %% Append to output
        newData = struct( ...
            'SampleName',          sampleName, ...
            'cs_area',             cs_area, ...
            'cs_radius',           cs_radius, ...
            'cs_ovlp_area',        cs_ovlp_area, ...
            'cs_ovlp_radius',      cs_ovlp_radius, ...
            'before_CentrosomeI',  before_CentrosomeI, ...
            'before_CentrosomeI_mean', before_CentrosomeI_mean, ...
            'cytopl_sum_area',     cytopl_sum_area, ...
            'MeanCsShift',         MeanCsShift, ...
            'StdCsShift',          StdCsShift, ...
            'CsShift',             CsShift, ...
            'MeanChrShift',        MeanChrShift, ...
            'StdChrShift',         StdChrShift, ...
            'ChrShift',            ChrShift, ...
            'MeanCytoplShift',     MeanCytoplShift, ...
            'StdCytoplShift',      StdCytoplShift, ...
            'CytoplasmShift',      CytoplasmShift);
        categorizedData.(category) = [categorizedData.(category), newData];
    end
end

%% Save
cd(path);
save('Celegans_all_samples.mat', 'categorizedData');
fprintf('\nAll samples processed: %d\n', nProcessed);

%% Local functions
function category = categorizeSample(name, is2024Plus)
% Return one of the category names defined in categorizedData.

if is2024Plus
    % 2024+: pro / meta / ana with one / two cell stage
    if contains(name, 'pro')
        cat = 'pro';   % Prophase
    elseif contains(name, 'ana')
        cat = 'ana';   % Anaphase
    else
        cat = 'meta';  % Metaphase
    end
    if contains(name, 'one')
        stage = 'one';
    elseif contains(name, 'two')
        stage = 'two';
    else
        % No stage token — fall back to meta_one or leave meta
        stage = '';
    end
    if isempty(stage)
        category = cat;   % no stage → put into top-level category
    else
        category = [cat '_' stage];
    end
else
    % Pre-2024: pro / meta / ana / telo only
    if contains(name, 'pro')
        category = 'pro';
    elseif contains(name, 'ana')
        category = 'ana';
    elseif contains(name, 'telo')
        category = 'telo';
    else
        category = 'meta';
    end
end
end

function out = ternary(cond, a, b)
if cond, out = a; else, out = b; end
end