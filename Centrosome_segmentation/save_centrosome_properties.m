function centrosomeStruct = save_centrosome_properties(RegionStats, pxSize, MidplaneCentrosome, MeanEmbryoBkg, Itb)
    % Function to calculate and store shape and intensity variables for centrosomes.
    % Inputs:
    %   RegionStats - Properties of detected regions (regionprops output)
    %   pxSize - Pixel size for physical scaling
    %   MidplaneCentrosome
    %   MeanEmbryoBkg - Mean background intensity of the embryo
    %   Itb - Binary mask image
    %   i, j - Indices for saving data
    
    % Initialize structure to store results
    centrosomeStruct = struct();

    % Extract the binary mask for the current object
    currentMask = false(size(Itb));
    currentMask(RegionStats.PixelIdxList) = true;

    %% Save shape variables
    centrosomeStruct.Radius = (RegionStats.EquivDiameter / 2) * pxSize;
    centrosomeStruct.EllipseArea = pi * ((RegionStats.MinorAxisLength / 2) * (RegionStats.MajorAxisLength / 2) * (pxSize^2));
    centrosomeStruct.MaskArea = RegionStats.Area * (pxSize^2);
    centrosomeStruct.VolumeSphere = (4 / 3) * pi * (((RegionStats.EquivDiameter / 2) * pxSize)^3); % Sphere assumption
    centrosomeStruct.VolumeEllipsoid = (4 / 3) * pi * (((RegionStats.MinorAxisLength / 2) * pxSize)^2) * ((RegionStats.MajorAxisLength / 2) * pxSize); % Ellipsoid assumption
    centrosomeStruct.Circularity = RegionStats.Circularity;
    centrosomeStruct.Centroid_X = RegionStats.Centroid(1);
    centrosomeStruct.Centroid_Y = RegionStats.Centroid(2);
    centrosomeStruct.AspectRatio = RegionStats.MinorAxisLength / RegionStats.MajorAxisLength;

    %% Save intensity variables
    % Create the intensity mask
    MidplaneCentrosMask = (MidplaneCentrosome - MeanEmbryoBkg) .* currentMask;
    MidplaneCentrosMask = max(0, MidplaneCentrosMask); % Convert negative values to 0
    MidplaneCentrosMask(~currentMask) = NaN; % Convert only zero values outside the ROI to NaN
    MidplaneCentrosMask1D = MidplaneCentrosMask(:); % Convert to 1D array

    centrosomeStruct.MeanIntensity = mean(MidplaneCentrosMask1D, 'omitnan');
    centrosomeStruct.SumIntensity = sum(MidplaneCentrosMask1D, 'omitnan');
end
