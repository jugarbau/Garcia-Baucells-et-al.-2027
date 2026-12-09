function [RegionStats_3D, SegMask_3D] = extract_3D_region_properties(SegMask_3D, x_Centrosome, y_Centrosome, midplane)

RegionStats_3D = regionprops3(SegMask_3D, {'Centroid', 'EquivDiameter', 'Volume', 'VoxelIdxList', 'VoxelList'}); 

% Sort regions by volume (largest first)
[~, ind] = sort([RegionStats_3D.Volume], 'descend');
RegionStats_3D = RegionStats_3D(ind, :);

% If more than one region detected, compare volumes and choose the correct centrosome
if height(RegionStats_3D) > 1 
    % Check the volume difference between the two largest regions
    VolumeDif = abs(RegionStats_3D.Volume(1) - RegionStats_3D.Volume(2)); 
    if VolumeDif < RegionStats_3D.Volume(1) / 2 % Similar objects: volume difference must be less than half the largest
        % Calculate distance from the pre-defined coordinates to each centroid
        Centr_coord = [x_Centrosome, y_Centrosome, midplane];  
        X1 = [Centr_coord; RegionStats_3D.Centroid(1, :)]; 
        X2 = [Centr_coord; RegionStats_3D.Centroid(2, :)]; 
        D1 = pdist(X1, 'euclidean');
        D2 = pdist(X2, 'euclidean');
        [~, idx] = min([D1, D2]); % Select the closest centroid

        % Remove the farthest centroid from the mask 
        del = ismember(1:height(RegionStats_3D), idx);  
        delind = find(~del); % Indices of the farthest region
        for n = 1:numel(delind)
            SegMask_3D(RegionStats_3D.VoxelIdxList{delind(n)}) = 0; 
        end

        % Keep only the closest (selected) centrosome
        RegionStats_3D = RegionStats_3D(idx, :);
    else
        % If the volumes differ significantly, select the largest object
        RegionStats_3D = RegionStats_3D(1, :); % Select the first row (largest volume)
    end
end
