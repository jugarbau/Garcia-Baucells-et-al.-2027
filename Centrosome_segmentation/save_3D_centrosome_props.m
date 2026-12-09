function [centrosomeStruct] = save_3D_centrosome_props(RegionStats_3D, pxSize, Zspacing, CroppedCentrosome3D, MeanEmbryoBkg, SegMask_3D)

    % Initialize structure to store results
    centrosomeStruct = struct();

    % Extract the binary mask for the current object
    currentMask = false(size(SegMask_3D));
    currentMask(RegionStats_3D.VoxelIdxList{1}) = true;

    %% Save shape variables
%     centrosomeStruct.Radius = (RegionStats_3D.EquivDiameter / 2) * pxSize;  % Assumes isotropic voxels (equal spacing in XY and Z)
    correctedVolume = RegionStats_3D.Volume * (pxSize^2 * Zspacing);
    correctedRadius = ((3 * correctedVolume) / (4 * pi))^(1/3); % Corrected equivalent radius from volume
    centrosomeStruct.Radius = correctedRadius;
    centrosomeStruct.Volume = correctedVolume;

    %% Save intensity variables
    % Create the intensity mask
    CentrosomeMask = (CroppedCentrosome3D - MeanEmbryoBkg) .* currentMask;
    CentrosomeMask = max(0, CentrosomeMask); % Convert negative values to 0
    CentrosomeMask(~currentMask) = NaN; % Convert only zero values outside the ROI to NaN
    CentrosomeMask1D = CentrosomeMask(:); % Convert to 1D array
    centrosomeStruct.MeanIntensity = mean(CentrosomeMask1D, 'omitnan');
    centrosomeStruct.SumIntensity = sum(CentrosomeMask1D, 'omitnan');

end
