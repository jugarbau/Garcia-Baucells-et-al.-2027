function[Seq2D, Seq3D] = centrosome_segmentation(NameString, MovieIndex, pxSize, NZSteps, Zspacing, sz_factor, fig_str, result_var, syncTimePointStr)

% Locate and go through folders
FolderPath = cd;
DirOutput = dir(strcat(FolderPath,'/', NameString));
FileNames = {DirOutput.name}';
cd(strcat(FolderPath,'/',FileNames{MovieIndex}));

FolderName = strcat(FolderPath,'/',FileNames{MovieIndex});
cd(FolderName);

% Load movie
load('movie.mat', 'mImage', 'nImage', 'Movie_wo_Bkg')
load('bleach_corr_factor.mat', 'corr_factor')
disp('GFP movie and bleach correction factor loaded.')

load(strcat(FolderName,'/','Centrosome_coordinates/Centrosome_coordinates.mat'), 'C')
load(strcat(FolderName,'/','Centrosome_coordinates/Embryo_background.mat'), 'E')
disp('Centrosome coordinates detected.')

% Photobleaching correction
NTimePoints = size(Movie_wo_Bkg,4);
Movie_wo_Bkgcorr = nan(size(Movie_wo_Bkg,1), size(Movie_wo_Bkg,2), NZSteps, NTimePoints);
for m = 1:NTimePoints
    for n = 1:NZSteps
        Movie_wo_Bkgcorr(:,:,n,m) = Movie_wo_Bkg(:,:,n,m).*corr_factor(:,m);
    end
end
MaxIntensityProjcorr = squeeze(max(Movie_wo_Bkgcorr,[], 3)); % Maximum intensity projection

if result_var == 1
    fileID = fopen('MetaphaseOnset.txt', 'r');
    if fileID == -1
        error('Unable to open MetaphaseOnset.txt file');
    end
    MetaphaseOnset = fscanf(fileID,'%d');
    fclose(fileID);
end

% Perform embryo shape analysis only if the timepoint is set to
% 'CytokinesisOnset' and if the data comes from One-cell stage embryos
if strcmp(syncTimePointStr, 'CytokinesisOnset') && sz_factor(1) == 1
    if result_var == 2 % MetaphaseOnset not in Seq folder, but in one of the previous folders
        TimeIndices = 1:size(MaxIntensityProjcorr,3);
        [xcoord_embryo, ycoord_embryo, Posterior, embryoI, Stats_e, embryo_perimeter] = AP_embryo_axis(MaxIntensityProjcorr, pxSize, TimeIndices);
    elseif result_var == 1 % MetaphaseOnset in Seq folder
        TimeIndices = MetaphaseOnset:size(MaxIntensityProjcorr,3);
        [xcoord_embryo, ycoord_embryo, Posterior, embryoI, Stats_e, embryo_perimeter] = AP_embryo_axis(MaxIntensityProjcorr, pxSize, TimeIndices);
    end
end

%% Pre-define constants for centrosome midplane detection
% Define the size of square regions
SquareSize_S = 15; % For midplane identification - 16 px
IntersectionLimit = ((SquareSize_S*2)^2)*0.2;
SquareSize_B = 30; % Comprises the whole centrosome - 30 px
SquareSize_Rescue = 5; % Small square size for centrosomes very close to each other - 8 px

% Centrosome numbers across time frames
NTimePoints = size(C,1)-1; % Determine number of timepoints based on saved centrosome coordinates (C)
csNumber = zeros(NTimePoints, 1); 
for i = 1:NTimePoints
    csNumber(i) = length(C{i+1,2}{:});  % Count centrosomes detected at each timepoint
end
MaxCentr = 2; % Maximum number of centrosomes to track

% Initialize structures to store results
Seq2D = struct();
Seq3D = struct();

% Pre-allocate variables
pos_S = nan(MaxCentr, 4);
midplane = nan(NTimePoints, MaxCentr);
atan_cs = nan(1, MaxCentr);
Seq2D.Centroid_X = nan(NTimePoints, MaxCentr);
Seq2D.Centroid_Y = nan(NTimePoints, MaxCentr);
Seq2D.MeanEmbryoBkg = nan(NTimePoints, MaxCentr);
Seq2D.Radius = nan(NTimePoints, MaxCentr);
Seq2D.RadiusRProfile = nan(NTimePoints, MaxCentr);
Seq2D.Itotal = nan(NTimePoints, MaxCentr);
Seq2D.AspectRatio = nan(NTimePoints, MaxCentr);
Seq2D.EllipseArea = nan(NTimePoints, MaxCentr);
Seq2D.MaskArea = nan(NTimePoints, MaxCentr); % Same as circle
Seq2D.VolumeSphere = nan(NTimePoints, MaxCentr);
Seq2D.Circularity = nan(NTimePoints, MaxCentr);
Seq2D.Cir_perfect = nan(NTimePoints, MaxCentr);
Seq2D.MeanIntensity = nan(NTimePoints, MaxCentr);
Seq2D.SumIntensity = nan(NTimePoints, MaxCentr);
Seq2D.PlaneDistance = nan(NTimePoints, MaxCentr);
Seq2D.centrosomesDistance = nan(1,NTimePoints);
Seq2D.centrosomesAPAngle = nan(1,NTimePoints);
Seq2D.centrosomeToAPAngle = nan(NTimePoints, MaxCentr);
Seq2D.centrosomeToSpindleAngle = nan(NTimePoints, MaxCentr);
Seq2D.centrosomeToAPDistance = nan(NTimePoints, MaxCentr);
Seq2D.centrosomeDistToCortex = nan(NTimePoints, MaxCentr);
Seq3D.MeanIntensity = nan(NTimePoints, MaxCentr);
Seq3D.SumIntensity = nan(NTimePoints, MaxCentr);
Seq3D.Volume = nan(NTimePoints, MaxCentr);
Seq3D.Radius = nan(NTimePoints, MaxCentr);
Seq3D.MeanEmbryoBkg = nan(NTimePoints, MaxCentr);

for i = 1:NTimePoints
    % Pre-extract data
    I = MaxIntensityProjcorr(:,:,i); % Maximum intensity projection
    x_Bkg = E{i+1,2}(1); % Embryo background x-coordinate
    y_Bkg = E{i+1,2}(2); % Embryo background y-coordinate
    SquareSize_S = 15; % Update for midplane identification

    % Initialize figure
    if strcmp(fig_str, 'on')
        figure(1);
    else
        figure('Visible', 'off'); % Create a hidden figure
    end

    for j = 1:csNumber(i)
        % Extract centrosome coordinates
        x_Centrosome = C{i+1, 2}{:}(j);
        y_Centrosome = C{i+1, 3}{:}(j);

        % Define the positions for the squares
        pos_S(j,:) = [x_Centrosome - SquareSize_S, y_Centrosome - SquareSize_S, SquareSize_S * 2, SquareSize_S * 2];
        pos_B = [x_Centrosome - SquareSize_B, y_Centrosome - SquareSize_B, SquareSize_B * 2, SquareSize_B * 2];
        pos_Bkg = [x_Bkg - SquareSize_B * sz_factor(1), y_Bkg - SquareSize_B * sz_factor(1), SquareSize_B * sz_factor(1) * 2, SquareSize_B * sz_factor(1) * 2];

        % Plot the maximum intensity projection
        imagesc(I); caxis([0 200]); axis image;
        title('Maximum intensity projection'); hold on;

        % Plot the regions (squares)
        rectangle('Position', pos_S(j,:), 'EdgeColor','r');
        rectangle('Position', pos_B, 'EdgeColor','g');
        rectangle('Position', pos_Bkg, 'EdgeColor','y');

        % Check for centrosomes that are too close to each other
        if j > 1
            % Compute area of intersection between adjacent square regions
            area_int1 = rectint(pos_S(j,:), pos_S(j-1,:));
            if area_int1 > IntersectionLimit
                % If they intersect significantly, use a smaller square for rescue
                pos_Rescue = [x_Centrosome - SquareSize_Rescue, y_Centrosome - SquareSize_Rescue, SquareSize_Rescue * 2, SquareSize_Rescue * 2];
                rectangle('Position', pos_Rescue, 'EdgeColor','r');

                % Update square size for both centrosomes
                SquareSize_S = SquareSize_Rescue;
            end
        end
    end

    for j = 1:csNumber(i)
        % Get centrosome coordinates
        x_Centrosome = C{i+1, 2}{:}(j);
        y_Centrosome = C{i+1, 3}{:}(j);

        % Create small square mask
        x_pos_S = [x_Centrosome - SquareSize_S, x_Centrosome + SquareSize_S, x_Centrosome + SquareSize_S, x_Centrosome - SquareSize_S];
        y_pos_S = [y_Centrosome - SquareSize_S, y_Centrosome - SquareSize_S, y_Centrosome + SquareSize_S, y_Centrosome + SquareSize_S];
        bw_S = poly2mask(x_pos_S, y_pos_S, nImage, mImage);

        % Create big square mask
        x_pos_B = [x_Centrosome - SquareSize_B, x_Centrosome + SquareSize_B, x_Centrosome + SquareSize_B, x_Centrosome - SquareSize_B];
        y_pos_B = [y_Centrosome - SquareSize_B, y_Centrosome - SquareSize_B, y_Centrosome + SquareSize_B, y_Centrosome + SquareSize_B];
        bw_B = poly2mask(x_pos_B, y_pos_B, nImage, mImage);

        % Masking the image with small and big squares
        Centrosome3D_S = bw_S .* double(Movie_wo_Bkgcorr(:,:,:,i)); % small square
        Centrosome3D_B = bw_B .* double(Movie_wo_Bkgcorr(:,:,:,i)); % big square

        % Midplane identification
        SumCentrosome = squeeze(sum(sum(Centrosome3D_S, 1, 'omitnan'), 2, 'omitnan')); % Sum intensity values inside small square in each z-plane

        % If the intensity variation is low, use max intensity for midplane identification, otherwise use sum of intensities
        %         if var(SumCentrosome) < 5e+08
        %             [~, midplane(i,j)] = max(max(max(Centrosome3D_S)));
        %         else
        [~, midplane(i,j)] = max(SumCentrosome);
        %         end

        % Extract the midplane (z-slice) for the big square mask (whole centrosome)
        MidplaneCentrosome = Centrosome3D_B(:,:,midplane(i,j));
        Seq2D.PlaneDistance(i,j) = midplane(i,j) * Zspacing; % Calculate plane distance

        % Define cropping ranges (ensure within image bounds and use integers)
        x_range_B = max(1, min(round(x_Centrosome - SquareSize_B:x_Centrosome + SquareSize_B), size(Movie_wo_Bkgcorr, 2)));
        y_range_B = max(1, min(round(y_Centrosome - SquareSize_B:y_Centrosome + SquareSize_B), size(Movie_wo_Bkgcorr, 1)));

        % Extract cropped 3D region for segmentation
        CroppedCentrosome3D = double(Movie_wo_Bkgcorr(y_range_B, x_range_B, :, i)); % For 3D segmentation

        % Embryo background calculation (cropped region)
        x_range_Bkg = max(1, min(round(x_Bkg - SquareSize_B * sz_factor(1):x_Bkg + SquareSize_B * sz_factor(1)), size(Movie_wo_Bkgcorr, 2)));
        y_range_Bkg = max(1, min(round(y_Bkg - SquareSize_B * sz_factor(1):y_Bkg + SquareSize_B * sz_factor(1)), size(Movie_wo_Bkgcorr, 1)));

        CroppedEmbryoBkg = double(Movie_wo_Bkgcorr(y_range_Bkg, x_range_Bkg, midplane(i,j), i));
        CroppedEmbryoBkg3D = double(Movie_wo_Bkgcorr(y_range_Bkg, x_range_Bkg, :, i));
        CroppedEmbryoBkg(CroppedEmbryoBkg == 0) = NaN; CroppedEmbryoBkg3D(CroppedEmbryoBkg3D == 0) = NaN;
        Seq2D.MeanEmbryoBkg(i,j) = mean(CroppedEmbryoBkg(:), 'omitnan');
        Seq3D.MeanEmbryoBkg(i,j) = mean(CroppedEmbryoBkg3D(:), 'omitnan');

        %% Segmentation of the centrosome (Otsu method)
        % Apply Gaussian filtering
        % Define 2D Gaussian Kernel
        h_size = 3; % Kernel size (3x3)
        h_sigma = 1; % Standard deviation
        h = fspecial('gaussian', h_size, h_sigma); % Generate 2D Gaussian kernel
        Ifilt2D = imfilter(MidplaneCentrosome, h, 'same', 'replicate'); % Apply the filter to 2D image
        %         Ifilt2D = imgaussfilt(MidplaneCentrosome, 1);

        % Define 3D Gaussian Kernel
        h_size = 3; % 3x3x3 kernel
        h_sigma = 1; % Standard deviation

        [x, y, z] = meshgrid(-floor(h_size/2):floor(h_size/2), ...
            -floor(h_size/2):floor(h_size/2), ...
            -floor(h_size/2):floor(h_size/2));
        h3D = exp(-(x.^2 + y.^2 + z.^2) / (2*h_sigma^2));
        h3D = h3D / sum(h3D(:)); % Normalize the kernel

        Ifilt3D = imfilter(CroppedCentrosome3D, h3D, 'same', 'replicate'); % Apply 3D Gaussian Filter
        %         Ifilt3D = imgaussfilt3(CroppedCentrosome3D, 1);

        % Extract nonzero intensity values after filtering
        intensity_2D = Ifilt2D(Ifilt2D > 0);
        intensity_3D = Ifilt3D(Ifilt3D > 0);

        % Normalize intensities of nonzero values
        intensity_2D = mat2gray(intensity_2D);
        intensity_3D = mat2gray(intensity_3D);

        % Compute Otsu’s thresholds for nonzero values only
        level_2D = multithresh(intensity_2D);
        level_3D = multithresh(intensity_3D);

        %         % Plot histograms with threshold lines
        %         figure;
        %         subplot(1,2,1);
        %         histogram(intensity_2D, 100, 'Normalization', 'probability', 'FaceColor', 'b');
        %         hold on;
        %         xline(level_2D, 'r', 'LineWidth', 2); % 2D threshold line
        %         title('2D Midplane Intensity Histogram');
        %         xlabel('Normalized Intensity');
        %         ylabel('Probability');
        %         legend('Intensity Distribution', 'Otsu Threshold');
        %
        %         subplot(1,2,2);
        %         histogram(intensity_3D, 100, 'Normalization', 'probability', 'FaceColor', 'r');
        %         hold on;
        %         xline(level_3D, 'b', 'LineWidth', 2); % 3D threshold line
        %         title('3D Volume Intensity Histogram');
        %         xlabel('Normalized Intensity');
        %         ylabel('Probability');
        %         legend('Intensity Distribution', 'Otsu Threshold');
        %         sgtitle('Comparison of 2D vs. 3D intensity thresholds');

        % ------ Apply the thresholds to the full images ------

        % Normalize the entire images (keeping zero regions at zero)
        Norm2D = zeros(size(Ifilt2D));
        Norm3D = zeros(size(Ifilt3D));

        mask2D = Ifilt2D > 0;  % Mask of valid pixels
        mask3D = Ifilt3D > 0;

        % Normalize nonzero intensities
        Norm2D(mask2D) = mat2gray(Ifilt2D(mask2D));
        Norm3D(mask3D) = mat2gray(Ifilt3D(mask3D));

        % Apply thresholding to get segmentation masks
        SegMask_2D = imbinarize(Norm2D, level_2D) & mask2D;
        SegMask_3D = imbinarize(Norm3D, level_3D) & mask3D;

        % Visualization of the midplane centrosome
        if strcmp(fig_str, 'on')
            figure(1);
        else
            figure('Visible', 'off'); % Create a hidden figure
        end

        %         % Visualize the result
        %         overlay = label2rgb(SegMask_2D, 'jet', 'k', 'shuffle');
        %         imshowpair(MidplaneCentrosome, overlay, 'blend'); title('Centrosome segmentation')

        imagesc(MidplaneCentrosome); axis image; caxis([0 200]); 
        title('Centrosome midplane (single plane)');
        set(gcf, 'Visible', fig_str); hold on

        %         % Image scaling for 3D plotting
        %         x_grid = pxSize:pxSize:pxSize*size(SegMask_3D,1);
        %         y_grid = pxSize:pxSize:pxSize*size(SegMask_3D,2);
        %         z_grid = Zspacing:Zspacing:Zspacing*NZSteps;
        %
        %         close all
        %         [X,Y,Z] = meshgrid(y_grid,x_grid,z_grid);
        %         isosurface(X,Y,Z,SegMask_3D);

        % Extract properties of 2D centrosome mask
        RegionStats = regionprops(SegMask_2D, {'Area', 'Centroid', 'Orientation', 'EquivDiameter', ...
            'MajorAxisLength', 'MinorAxisLength', 'Circularity', 'PixelList', 'PixelIdxList'});

        % Sort the regions by area (largest first)
        [~, ind] = sort([RegionStats.Area], 'descend');
        RegionStats = RegionStats(ind);

        % Extract properties of 3D centrosome mask
        [RegionStats_3D, SegMask_3D] = extract_3D_region_properties(SegMask_3D, x_Centrosome, y_Centrosome, midplane(i,j));

        % If more than one region detected, compare areas and choose the correct centrosome
        if numel(RegionStats) > 1
            % Check the area difference between the two largest regions
            AreaDif = abs(RegionStats(1).Area - RegionStats(2).Area);
            if AreaDif < RegionStats(1).Area / 2 % Similar objects: difference in area must be less than half the largest
                % Calculate distance from the pre-defined coordinates to each centroid
                Centr_coord = [x_Centrosome, y_Centrosome];
                X1 = [Centr_coord; RegionStats(1).Centroid];
                X2 = [Centr_coord; RegionStats(2).Centroid];
                D1 = pdist(X1, 'euclidean');
                D2 = pdist(X2, 'euclidean');
                [~, idx] = min([D1, D2]); % Select the closest centroid

                % Remove the farthest centroid from the mask
                del = ismember(1:numel(RegionStats), idx);
                delind = find(~del);
                for n = 1:numel(delind)
                    SegMask_2D(RegionStats(delind(n)).PixelIdxList) = 0;
                end

                % Keep only the closest (selected) centrosome
                RegionStats = RegionStats(idx);
            else
                % If the areas differ significantly, select the largest object
                RegionStats = RegionStats(1);
            end
        elseif csNumber(i) > 1
            % Only one object detected in the ROI
            % Radial profiling to analyze the intensity distribution around the centrosome centroid
            c_step = 1;
            Image = MidplaneCentrosome - Seq2D.MeanEmbryoBkg(i,j);
            [Seq2D.RadiusRProfile(i,j), Seq2D.Itotal(i,j), ~] = estimate_radius_from_radial_profile(Image, RegionStats, pxSize, c_step, SquareSize_B);
        end

        % Calculate centrosome circularity using an empirical formula (for 63X)
        Seq2D.Cir_perfect(i,j) = (0.9996 * (RegionStats.EquivDiameter / 2)^2 + 0.1771 * (RegionStats.EquivDiameter / 2) + 0.4907) ...
            / ((RegionStats.EquivDiameter / 2)^2 + -0.7655 * (RegionStats.EquivDiameter / 2) + 0.185); % Circularity formula

        % Ellipse fitting using region properties
        theta = linspace(0, 2 * pi, 100);
        col = (RegionStats.MajorAxisLength / 2) * cos(theta);
        row = (RegionStats.MinorAxisLength / 2) * sin(theta);

        % Transformation matrix for centering and orienting the ellipse
        M = makehgtform('translate', [RegionStats.Centroid, 0], 'zrotate', deg2rad(-1 * RegionStats.Orientation));
        D = M * [col; row; zeros(1, numel(row)); ones(1, numel(row))];

        % Plot the fitted ellipse
        plot(D(1, :), D(2, :), 'r', 'LineWidth', 0.5);

        % Calculate centrosome angles and distances only if the timepoint
        % is 'CytokinesisOnset' and if the data comes from One-cell stage embryos
        if strcmp(syncTimePointStr, 'CytokinesisOnset') && sz_factor(1) == 1
            if result_var == 2 % MetaphaseOnset not in Seq folder, but in one of the previous folders
                [Seq2D.centrosomeToAPAngle(i,j), Seq2D.centrosomeToAPDistance(i,j), Seq2D.centrosomeDistToCortex(i,j), atan_cs(j)] = calculate_centrosome_angles_distances(RegionStats, embryo_perimeter, xcoord_embryo, ycoord_embryo, pxSize, fig_str);
            elseif result_var == 1 && i >= MetaphaseOnset % MetaphaseOnset in Seq folder
                [Seq2D.centrosomeToAPAngle(i,j), Seq2D.centrosomeToAPDistance(i,j), Seq2D.centrosomeDistToCortex(i,j), atan_cs(j)] = calculate_centrosome_angles_distances(RegionStats, embryo_perimeter, xcoord_embryo, ycoord_embryo, pxSize, fig_str);
            end
        end

        %% Resolve small centrosomes very close to each other using Watershed transform
        % Check if watershed is required
        if (RegionStats.EquivDiameter/2) < sz_factor(2)/pxSize && csNumber(i) == 1 && RegionStats.MinorAxisLength/RegionStats.MajorAxisLength < 0.8 % Only when centrosome radius < 1 um, coordinates only saved saved for one point, and aspect ratio below 0.8

            % Apply watershed transform for 2D mask
            BW = SegMask_2D;
            D_negation = -bwdist(~BW); % Euclidean distance transform of the binary mask
            L = watershed(D_negation);
            if any(L(:) == 3) % Correct for oversegmentation
                [~,idx] = min(L.');
                for m = 1:length(idx)
                    L(m,(idx(m)+1):size(L,2)) = 2;
                end
            end
            BW(L == 0) = 0;
            [labeledImage, numObjects] = bwlabel(BW);

            if numObjects > 1 % If now two separate objects
                midplane(i,2) = midplane(i,1); % Same midplane for both centrosomes
                RegionStats = regionprops(labeledImage, {'Area','Centroid','Orientation','EquivDiameter'...
                    'MajorAxisLength','MinorAxisLength', 'Circularity', 'PixelList', 'PixelIdxList'});
                [~, ind] = sort([RegionStats.Area], 'descend');
                RegionStats = RegionStats(ind);

                for j = 1:MaxCentr % Only save results from the 2 biggest mask areas
                    % Ellipse fit - calculate the ellipse line
                    theta = linspace(0,2*pi);
                    col = (RegionStats(j).MajorAxisLength/2)*cos(theta);
                    row = (RegionStats(j).MinorAxisLength/2)*sin(theta);
                    M = makehgtform('translate',[RegionStats(j).Centroid, 0],'zrotate',deg2rad(-1*RegionStats(j).Orientation));
                    D = M*[col;row;zeros(1,numel(row));ones(1,numel(row))];

                    % Plot the fitted ellipse
                    hold on; plot(D(1,:),D(2,:),'r','LineWidth',0.5)

                    %% Save shape and intensity variables
                    centrosomeStruct2D = save_centrosome_properties(RegionStats(j), pxSize, MidplaneCentrosome, Seq2D.MeanEmbryoBkg(i,j), SegMask_2D);

                    Seq2D.Radius(i,j) = centrosomeStruct2D.Radius;
                    Seq2D.AspectRatio(i,j) = centrosomeStruct2D.AspectRatio;
                    Seq2D.Centroid_X(i,j) = centrosomeStruct2D.Centroid_X;
                    Seq2D.Centroid_Y(i,j) = centrosomeStruct2D.Centroid_Y;
                    Seq2D.VolumeSphere(i,j) = centrosomeStruct2D.VolumeSphere;
                    Seq2D.EllipseArea(i,j) = centrosomeStruct2D.EllipseArea;
                    Seq2D.MaskArea(i,j) = centrosomeStruct2D.MaskArea;
                    Seq2D.Circularity(i,j) = centrosomeStruct2D.Circularity;
                    Seq2D.MeanIntensity(i,j) = centrosomeStruct2D.MeanIntensity;
                    Seq2D.SumIntensity(i,j) = centrosomeStruct2D.SumIntensity;

                end

            elseif RegionStats.MinorAxisLength/RegionStats.MajorAxisLength < 0.8
                disp('Watershed transform did not work.')

                Seq2D.Radius(i,j) = nan;
                Seq2D.AspectRatio(i,j) = nan;
                Seq2D.Centroid_X(i,j) = nan;
                Seq2D.Centroid_Y(i,j) = nan;
                Seq2D.VolumeSphere(i,j) = nan;
                Seq2D.EllipseArea(i,j) = nan;
                Seq2D.MaskArea(i,j) = nan;
                Seq2D.Circularity(i,j) = nan;
                Seq2D.MeanIntensity(i,j) = nan;
                Seq2D.SumIntensity(i,j) = nan;
            end
        else

            % Save shape and intensity variables
            centrosomeStruct2D = save_2D_centrosome_props(RegionStats, pxSize, MidplaneCentrosome, Seq2D.MeanEmbryoBkg(i,j), SegMask_2D);

            Seq2D.Radius(i,j) = centrosomeStruct2D.Radius;
            Seq2D.AspectRatio(i,j) = centrosomeStruct2D.AspectRatio;
            Seq2D.Centroid_X(i,j) = centrosomeStruct2D.Centroid_X;
            Seq2D.Centroid_Y(i,j) = centrosomeStruct2D.Centroid_Y;
            Seq2D.VolumeSphere(i,j) = centrosomeStruct2D.VolumeSphere;
            Seq2D.EllipseArea(i,j) = centrosomeStruct2D.EllipseArea;
            Seq2D.MaskArea(i,j) = centrosomeStruct2D.MaskArea;
            Seq2D.Circularity(i,j) = centrosomeStruct2D.Circularity;
            Seq2D.MeanIntensity(i,j) = centrosomeStruct2D.MeanIntensity;
            Seq2D.SumIntensity (i,j) = centrosomeStruct2D.SumIntensity;

            if numel(RegionStats) == height(RegionStats_3D) % Only when the number of detected centrosomes is the same in 2D and 3D
                centrosomeStruct3D = save_3D_centrosome_props(RegionStats_3D, pxSize, Zspacing, CroppedCentrosome3D, Seq3D.MeanEmbryoBkg(i,j), SegMask_3D);

                Seq3D.MeanIntensity(i,j) = centrosomeStruct3D.MeanIntensity;
                Seq3D.SumIntensity(i,j) = centrosomeStruct3D.SumIntensity;
                Seq3D.Volume(i,j) = centrosomeStruct3D.Volume;
                Seq3D.Radius(i,j) = centrosomeStruct3D.Radius;
            end
        end

        %% Eliminate centrosomes out of focus
        % Define z-stack boundaries
        MinZ = 1;
        MaxZ = NZSteps;

        % Extract region properties
        try
            objectVoxels = RegionStats_3D.VoxelList; % List of voxel coordinates
            % Try to access as cell array first
            uniqueZ = unique(objectVoxels{1,1}(:,3)); % Unique z-planes occupied by the centrosome
        catch
            % If that fails, try as regular matrix
            uniqueZ = unique(objectVoxels(:,3));
        end

        % Check if the object touches the top or bottom of the z-stack
        TouchesTop = any(uniqueZ == MaxZ);
        TouchesBottom = any(uniqueZ == MinZ);

        % Identify surface voxels
        voxelIndices = RegionStats_3D.VoxelIdxList{1};  % Extract voxel indices
        mask3D = false(size(SegMask_3D));
        mask3D(voxelIndices) = true;  % Create binary mask of the object

        % Compute 3D surface of the object
        surfaceVoxels = bwperim(mask3D, 26);  % Get the surface voxels (26-connectivity for 3D)

        % Get coordinates of all surface voxels
        surfaceVoxelIndices = find(surfaceVoxels);
        [xSurf, ySurf, zSurf] = ind2sub(size(surfaceVoxels), surfaceVoxelIndices);

        % Find boundary voxels (those touching the image edges)
        boundaryVoxels = (xSurf == 1) | (xSurf == size(mask3D,1)) | ...
            (ySurf == 1) | (ySurf == size(mask3D,2)) | ...
            (zSurf == MinZ) | (zSurf == MaxZ);

        % Compute missing surface fraction
        totalSurface = length(surfaceVoxelIndices);
        missingSurface = sum(boundaryVoxels);
        missingSurfaceFraction = missingSurface / totalSurface;
        significantSurfaceLoss = missingSurfaceFraction > 0.2; % Threshold for missing surface (>20% missing)
        
        % If the object is truncated or missing significant surface, exclude it
        if significantSurfaceLoss || TouchesTop || TouchesBottom
            % Set both 2D and 3D variables to NaN
            Seq2D.Radius(i,j) = nan;
            Seq2D.RadiusRProfile(i,j) = nan;
            Seq2D.AspectRatio(i,j) = nan;
            Seq2D.VolumeSphere(i,j) = nan;
            Seq2D.EllipseArea(i,j) = nan;
            Seq2D.MaskArea(i,j) = nan;
            Seq2D.Circularity(i,j) = nan;
            Seq2D.Cir_perfect(i,j) = nan;
            Seq2D.MeanIntensity(i,j) = nan;
            Seq2D.SumIntensity(i,j) = nan;
            Seq2D.Itotal(i,j) = nan;
            Seq2D.centrosomeToAPAngle(i,j) = nan;
            atan_cs(j) = nan;

            % Set 3D-related variables to NaN
            Seq3D.Volume(i,j) = nan;
            Seq3D.Radius(i,j) = nan;
            Seq3D.MeanIntensity(i,j) = nan;
            Seq3D.SumIntensity(i,j) = nan;
        end

    end
    % Calculate centrosome to spindle angle only if the timepoint is 'CytokinesisOnset' and if the data comes from One-cell stage embryos
    if strcmp(syncTimePointStr, 'CytokinesisOnset') && sz_factor(1) == 1
        if result_var == 2 % MetaphaseOnset not in Seq folder, but in one of the previous folders
            Seq2D.centrosomesAPAngle(i) = angle_AP_centrosomes_axis(Seq2D.Centroid_X(i,:), Seq2D.Centroid_Y(i,:), Posterior, embryoI, Stats_e, fig_str);
            for j = 1:MaxCentr
                Seq2D.centrosomeToSpindleAngle(i,j) = wrapTo180((atan_cs(j) - atan((Seq2D.Centroid_Y(i,2)-Seq2D.Centroid_Y(i,1))/...
                    (Seq2D.Centroid_X(i,2)-Seq2D.Centroid_X(i,1)))) * 180/pi);
            end
        elseif result_var == 1 && i >= MetaphaseOnset % MetaphaseOnset in Seq folder
            Seq2D.centrosomesAPAngle(i) = angle_AP_centrosomes_axis(Seq2D.Centroid_X(i,:), Seq2D.Centroid_Y(i,:), Posterior, embryoI, Stats_e, fig_str);
            for j = 1:MaxCentr
                Seq2D.centrosomeToSpindleAngle(i,j) = wrapTo180((atan_cs(j) - atan((Seq2D.Centroid_Y(i,2)-Seq2D.Centroid_Y(i,1))/...
                    (Seq2D.Centroid_X(i,2)-Seq2D.Centroid_X(i,1)))) * 180/pi);
            end
        end
    end
end

%% Calculate distance between centrosomes
midplane(midplane == 0) = NaN;
for i = 1:NTimePoints
    P = [Seq2D.Centroid_X(i,1), Seq2D.Centroid_Y(i,1), midplane(i,1) * (Zspacing/pxSize); ...
        Seq2D.Centroid_X(i,2), Seq2D.Centroid_Y(i,2), midplane(i,2) * (Zspacing/pxSize)];
    Seq2D.centrosomesDistance(i) = pdist(P,'euclidean') * pxSize;
end

% Load timestamps
load('timestamps.mat', 'TimestampsNew');
Seq2D.Timestamps = TimestampsNew;

cd ..
end
