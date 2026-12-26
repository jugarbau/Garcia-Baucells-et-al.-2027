% Batch analysis of C. elegans confocal and Brillouin data. The script walks
% a user-defined root directory organised as <root>/<date folder>/<sample folder>/
% and, for each sample folder, loads the GFP confocal and segmentation images
% (before and after). Centrosome and chromosome masks are obtained from
% existing files or, when missing, by an interactive ROI editor whose
% role is to separate centrosomes from chromosomes within the segmentation
% mask. The Brillouin shift and R2 maps are reconstructed from an HDF5 raw
% file (preferred) or a CSV table, and pixels below a quality threshold are
% discarded. The before and after masks are combined into overlap masks
% (centrosome and chromosome) that are multiplied against the Brillouin map
% after it has been interpolated to the confocal image size, so that pixel
% grids match and only the overlapping regions of interest are kept for
% centrosome, chromosome and background (k-means clustered) analysis.
% Variables are saved to variables.mat.
% Author: Julia Garcia Baucells, 2024

close all
clear
clc

path = '/Users/julia/Desktop/Julia - C.elegans paper/TIFF';
addpath('internal functions');

Qthr     = 0.8;   % Quality threshold applied to R2
StepSize = 0.6;

%% User prompt
doPlots = strcmpi(strtrim(input('Plot figures and stop at debug points? [y]es/[n]o : ', 's')), 'y');

if doPlots
    dbstop in Brillouin_Celegans_analysis.m at 143
    dbstop in Brillouin_Celegans_analysis.m at 152
    dbstop in Brillouin_Celegans_analysis.m at 174
    dbstop in Brillouin_Celegans_analysis.m at 267
    dbstop in Brillouin_Celegans_analysis.m at 315
end

%% Date folders
rootDir  = dir(path);
dateIdx  = find([rootDir.isdir] & ~ismember({rootDir.name}, {'.','..'}));
dateDirs = {rootDir(dateIdx).name};

fprintf('Date folders: %d\n\n', numel(dateDirs));

nProcessed = 0;

for d = 1:numel(dateDirs)
    dateFolder = dateDirs{d};
    datePath   = fullfile(path, dateFolder);

    %% Sample folders
    dateDir    = dir(datePath);
    sampleIdx  = find([dateDir.isdir] & ~ismember({dateDir.name}, {'.','..'}));
    sampleDirs = {dateDir(sampleIdx).name};

    fprintf('--- %s : %d samples ---\n', dateFolder, numel(sampleDirs));

    for s = 1:numel(sampleDirs)

        sampleName = sampleDirs{s};
        nProcessed = nProcessed + 1;
        fprintf('=== [%s] %s ===\n', dateFolder, sampleName);

        cd(fullfile(datePath, sampleName));

        matfilename = 'segmented_images.mat';

        if isfile(matfilename)
            load(matfilename)

            if doPlots
                figure('Name', 'Before');
                subplot(1, 3, 1), imagesc(before_Confocal),       axis image, title('Confocal');   set(gca,'XTick',[],'YTick',[]);
                subplot(1, 3, 2), imagesc(before_CentrosomeMask), axis image, title('Centrosomes'); set(gca,'XTick',[],'YTick',[]);
                subplot(1, 3, 3), imagesc(before_ChromosomeMask), axis image, title('Chromosomes'); set(gca,'XTick',[],'YTick',[]);

                figure('Name', 'After');
                subplot(1, 3, 1), imagesc(after_Confocal),       axis image, title('Confocal');   set(gca,'XTick',[],'YTick',[]);
                subplot(1, 3, 2), imagesc(after_CentrosomeMask), axis image, title('Centrosomes'); set(gca,'XTick',[],'YTick',[]);
                subplot(1, 3, 3), imagesc(after_ChromosomeMask), axis image, title('Chromosomes'); set(gca,'XTick',[],'YTick',[]);
            end

        else
            % Load GFP images (confocal + Simple Segmentation)
            raw = [ dir('*GFP*.tif'); dir('*GFP*.TIF'); ...
                dir('*GFP*.png'); dir('*GFP*.PNG') ];

            % Keep only files that also contain 'before' or 'after'
            keep = false(numel(raw), 1);
            for r = 1:numel(raw)
                nm = raw(r).name;
                keep(r) = (contains(nm, 'before') || contains(nm, 'after')) ...
                    && ~contains(nm, 'BF');
            end
            imgdir = raw(keep);

            before_SimpleSegmented = []; before_Confocal = [];
            after_SimpleSegmented  = []; after_Confocal  = [];

            for l = 1:numel(imgdir)
                imgName = imgdir(l).name;
                [~,~,ext] = fileparts(imgName);

                if contains(imgName, 'before')
                    if contains(imgName, 'Simple Segmentation')
                        seg = imread(imgName);
                        if strcmpi(ext, '.png')
                            % PNG: objects=0, background=255 -> flip to objects=1, bkg=0
                            seg = double(seg > 0);          % 0 stays 0, 255 -> 1
                            seg = ~seg;                     % objects 1, bkg 0
                        end
                        before_SimpleSegmented = double(seg);
                    else
                        before_Confocal = imread(imgName);
                    end
                elseif contains(imgName, 'after')
                    if contains(imgName, 'Simple Segmentation')
                        seg = imread(imgName);
                        if strcmpi(ext, '.png')
                            seg = double(seg > 0);
                            seg = ~seg;
                        end
                        after_SimpleSegmented = double(seg);
                    else
                        after_Confocal = imread(imgName);
                    end
                end
            end

            before_SimpleSegmented = imfill(before_SimpleSegmented, 'holes'); % Fill holes
            after_SimpleSegmented = imfill(after_SimpleSegmented, 'holes'); % Fill holes

            if doPlots
                figure('Name', 'Before');
                subplot(1, 2, 1), imagesc(before_Confocal),        axis image, title('Before Confocal'); set(gca,'XTick',[],'YTick',[]);
                subplot(1, 2, 2), imagesc(before_SimpleSegmented), axis image, title('Before Simple Segmentation'); set(gca,'XTick',[],'YTick',[]);

                figure('Name', 'After');
                subplot(1, 2, 1), imagesc(after_Confocal),         axis image, title('After Confocal'); set(gca,'XTick',[],'YTick',[]);
                subplot(1, 2, 2), imagesc(after_SimpleSegmented),  axis image, title('After Simple Segmentation'); set(gca,'XTick',[],'YTick',[]);
            end

            % before centrosome / chromosome split
            if isfile('Centrosome Segmentation_before.png') || isfile('Chromosome Segmentation_before.png')
                before_CentrosomeMask = imread('Centrosome Segmentation_before.png');
                before_ChromosomeMask = imread('Chromosome Segmentation_before.png');
            else
                if doPlots
                    close all
                    myimage01 = before_SimpleSegmented*255;
                    roiwindow = CROIEditor(myimage01); disp('Define area containing centrosomes');
                    addlistener(roiwindow,'MaskDefined',@your_roi_defined_callback)
                    CentrosomeArea = roiwindow.roi;
                    close all
                    before_CentrosomeMask = double(CentrosomeArea).*double(before_SimpleSegmented);
                    before_ChromosomeMask = imcomplement(CentrosomeArea).*double(before_SimpleSegmented);
                    imwrite(before_CentrosomeMask, 'Centrosome Segmentation_before.png');
                    imwrite(before_ChromosomeMask, 'Chromosome Segmentation_before.png');
                else
                    fprintf('  [WARN] no before segmentation PNGs found and doPlots=false — skipping sample.\n');
                    continue;
                end
            end

            % after centrosome / chromosome split
            if isfile('Centrosome Segmentation_after.png') || isfile('Chromosome Segmentation_after.png')
                after_CentrosomeMask = imread('Centrosome Segmentation_after.png');
                after_ChromosomeMask = imread('Chromosome Segmentation_after.png');
            else
                if doPlots
                    close all
                    myimage02 = after_SimpleSegmented*255;
                    roiwindow = CROIEditor(myimage02); disp('Define area containing centrosomes');
                    addlistener(roiwindow,'MaskDefined',@your_roi_defined_callback)
                    CentrosomeArea = roiwindow.roi;
                    close all
                    after_CentrosomeMask = double(CentrosomeArea).*double(after_SimpleSegmented);
                    after_ChromosomeMask = imcomplement(CentrosomeArea).*double(after_SimpleSegmented);
                    imwrite(after_CentrosomeMask, 'Centrosome Segmentation_after.png');
                    imwrite(after_ChromosomeMask, 'Chromosome Segmentation_after.png');
                else
                    fprintf('  [WARN] no after segmentation PNGs found and doPlots=false — skipping sample.\n');
                    continue;
                end
            end

            save(matfilename, ...
                'before_Confocal','after_Confocal', ...
                'before_CentrosomeMask','before_ChromosomeMask', ...
                'after_CentrosomeMask','after_ChromosomeMask')
        end

        % Sum between before and after segmented images
        Cs_ovlp = logical(before_CentrosomeMask) + logical(after_CentrosomeMask);
        Chr_ovlp = logical(before_ChromosomeMask) + logical(after_ChromosomeMask);

        % Reconstruct data
        BLS_path = cd;

        hdf5Files = [ dir('*BrillouinRawdata*.hdf5'); dir('*BrillouinRawdata*.HDF5') ];
        csvFiles  = dir('*BrillouinData.csv');

        if ~isempty(hdf5Files)
            fprintf('  [HDF5] %s\n', hdf5Files(1).name);

            [data, N_raw, N_ref] = RawDataHandler_HDF5(BLS_path);
            [x_um, y_um, z_um, nX, nY, nZ] = getXYZ(data);
            typ_data = data.get_typical_data();
            shift_img = ReconstructImage(typ_data.shift, x_um, y_um, z_um);
            R2_img    = ReconstructImage(typ_data.R2,    x_um, y_um, z_um);

        elseif ~isempty(csvFiles)
            fprintf('  [CSV]  %s\n', csvFiles(1).name);

            [data, N_raw, N_ref] = RawDataHandler(BLS_path);
            [x_um, y_um, z_um, nX, nY, nZ] = getXYZ(data);
            CSVtbl = data.getCSVtable();
            shift_img = CSVtbl(:,12);
            shift_img = ReconstructImage(shift_img, x_um, y_um, z_um);
            R2_img    = CSVtbl(:,14);
            R2_img    = ReconstructImage(R2_img,    x_um, y_um, z_um);
            shift_img = shift_img';
            R2_img = R2_img';

        else
            fprintf('  [NO BLS DATA] neither *BrillouinRawdata*.hdf5 nor *BrillouinData.csv found — skipping reconstruction.\n');
            continue;
        end

        % Filter out bad R2 pixel values
        [RowNrs,ColNrs] = find(R2_img<Qthr);
        for ii = 1:length(RowNrs)
            shift_img(RowNrs(ii),ColNrs(ii)) = NaN; % eliminate shift values below the R2 quality threshold
        end
        %     figure()
        %     imagesc(R2_img); axis image; colormap hot; colorbar; caxis([0.6 1]);

        % Rescale shift and width images to the size of the confocal/segmented image
        if exist('before_Confocal', 'var')
            [Ix, Iy] = size(before_Confocal);
        end
        [ix, iy] = size(shift_img);
        shift_img_resz = imresize(shift_img,[Ix Iy], 'bilinear', 'Colormap', 'original');

        % Pixel size confocal changes with FOV size (also slight difference
        % between x & y direction)
        pxSize = sqrt((ix*iy)*StepSize^2/(Ix*Iy));
        % Scale bar
        Scalebar_length = 2;
        x_location = Iy-8;
        y_location = Ix-1;

        % Plotting compare the interpolated image with the original one
        if doPlots
            figure()
            subplot(1,2,1); imagesc(shift_img); colormap jet; colorbar; axis image; hold on
            set(gca,'XTick',[], 'YTick', []); hold on
            %             quiver(iy-3,ix,Scalebar_length/0.6,0,'w','LineWidth', 3,'ShowArrowHead','off')
            subplot(1,2,2); imagesc(shift_img_resz); colormap jet; colorbar; axis image; hold on
            set(gca,'XTick',[], 'YTick', []); hold on
            quiver(x_location,y_location,Scalebar_length/pxSize,0,'w','LineWidth', 3,'ShowArrowHead','off')
        end
        %     figure()
        %     subplot(1,2,1); imagesc(width_img); colormap parula; colorbar; axis image
        %     subplot(1,2,2); imagesc(width_img_resz); colormap parula; colorbar; axis image

        % Calculate the overlapping mask
        Cs_ovlp_excl = Cs_ovlp;
        Cs_ovlp_excl(Cs_ovlp_excl==1) = 0; Cs_ovlp_excl(Cs_ovlp_excl>1) = 1;
        Cs_ovlp_incl = Cs_ovlp; Cs_ovlp_incl(Cs_ovlp_incl>1) = 1;

        Chr_ovlp_excl = Chr_ovlp;
        Chr_ovlp_excl(Chr_ovlp_excl==1) = 0; Chr_ovlp_excl(Chr_ovlp_excl>1) = 1;
        Chr_ovlp_incl = Chr_ovlp; Chr_ovlp_incl(Chr_ovlp_incl>1) = 1;

        % Apply mask to shift map
        CentrosomeShift = double(Cs_ovlp_excl).*shift_img_resz;
        ChromosomeShift = double(Chr_ovlp_excl).*shift_img_resz;

        % Unsupervised cytoplasm cluster-based segmentation
        k = 8; % number of clusters
        G = uint8(255*mat2gray(shift_img_resz));
        L = imsegkmeans(G,k);
        % figure(); imagesc(L); axis image; colorbar
        Cytopl_test_mean = nan(1,k);
        for j = 1:k
            LL = L;
            LL(LL~=j)=0; LL = double(LL); LL(LL>1)=1;
            Cytopl_test = double(LL).*imcomplement(double(Chr_ovlp_incl)).*imcomplement(double(Cs_ovlp_incl)).*shift_img_resz;
            Cytopl_test(Cytopl_test==0) = NaN;
            Cytopl_test_mean(j) = mean(Cytopl_test(:), 'omitnan');
        end
        [~,min_cytopl] = min(Cytopl_test_mean);
        LL = L; LL(LL~=min_cytopl)=0; LL = double(LL); LL(LL>1)=1;
        CytoplMask = bwareaopen(LL,3); % Remove isolated pixels
        CytoplShift = double(CytoplMask).*imcomplement(double(Chr_ovlp_incl)).*imcomplement(double(Cs_ovlp_incl)).*shift_img_resz;

        % Plotting
        if doPlots
            figure()
            subplot(1,3,1); imagesc(CentrosomeShift); colormap jet; colorbar;  caxis([6.1 6.7]); %caxis([6.1 6.6]); caxis([7.7 8.3])
            axis image; title('Centrosome(s)'); hold on; set(gca,'XTick',[], 'YTick', []);
            subplot(1,3,2); imagesc(ChromosomeShift); colormap jet; colorbar;  caxis([6.1 6.7]); 
            axis image; title('Chromosomes'); hold on; set(gca,'XTick',[], 'YTick', []);
            subplot(1,3,3); imagesc(CytoplShift); colormap jet; colorbar;  caxis([6.1 6.7]);
            axis image; title('Background'); hold on; set(gca,'XTick',[], 'YTick', []);
            quiver(x_location,y_location,Scalebar_length/pxSize,0,'w','LineWidth', 3,'ShowArrowHead','off')
        end

        % Save centrosome fluorescence intensity
        if exist('before_Confocal', 'var')
            before_CentrosomeI = double(before_Confocal).*double(before_CentrosomeMask);
            after_CentrosomeI = double(after_Confocal).*double(after_CentrosomeMask);
        end

        if doPlots
            close all
        end

        % Execute this command only if there is significant overlapping of centrosome masks
        % save('variables', '-regexp', '^(?!(path|BLS_path|NumberFolders|pat|sample_idx|counter|DirOutput|FileNames|i|j|L|LL|K|k|G)$).')
        % Save variables.mat only if the destination file already exists
        if isfile('variables.mat')
            save('variables', '-regexp', '^(?!(path|BLS_path|NumberFolders|pat|sample_idx|counter|DirOutput|FileNames|i|j|L|LL|K|k|G)$).')
        else
            fprintf('  [SKIP save] no variables.mat in this folder — not saving.\n');
        end
    end
end