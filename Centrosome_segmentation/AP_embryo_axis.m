function [xcoord_embryo, ycoord_embryo, Posterior, embryoI, Stats_e, embryo_perimeter] = AP_embryo_axis(MaxIntensityProjcorr, pxSize, TimeIndices)

max_stackMovie = max(MaxIntensityProjcorr(:,:,TimeIndices), [], 3, 'omitnan');
I = uint8(max_stackMovie);

% Gaussian filter - blurring of the image
h_size = 8;
h_sigma = 4;
h = fspecial('gaussian', h_size, h_sigma);
Ifilt = imfilter(I, h, 'replicate');
% figure(); hold on; imagesc(Ifilt); axis image

L = imsegkmeans(Ifilt,4).*10; % Multiply by 10 so as not to confuse the labels 

% Calculate mean intensity for each cluster
clusterMeans = zeros(1, max(L(:)));
for label = 1:max(L(:))
    clusterMeans(label) = mean(Ifilt(L == label));
end
[~, sortedLabels] = sort(clusterMeans); % Sort cluster means in ascending order
% Determine which label corresponds to the signal and which to the background
signalLabel = sortedLabels(3);  % Third smallest mean intensity
backgroundLabel = sortedLabels(1);  % Smallest mean intensity
% Set the label corresponding to the mean intensity between signal and background to 2
meanIntensityLabel = sortedLabels(2);  % Second smallest mean intensity
L(L == meanIntensityLabel) = 2;
% Swap backgroundLabel and signalLabel
L(L == backgroundLabel) = 1;  % Assign signal label (3) to background
L(L == signalLabel) = 3;  % Assign background label (1) to signal
L(L==1) = 0; L(L>1) = 1;
% figure(); hold on; imagesc(L); axis image

% Edge refinement
radius = 5; 
se = strel('disk', radius); 
L = imerode(L, se); 
L = imopen(L, se); 
L = imclose(L, se); 

% Further smoothing with Gaussian filter
L = imgaussfilt(double(L), 2); % Apply Gaussian smoothing
L = L > 0.5; % Convert back to binary

% Apply active contour for final refinement
L = activecontour(Ifilt, L, 50, 'edge');

% Label connected components
embryoI = bwlabel(L, 4);

Coordinates = textread('PosteriorCoordinates.txt','%s',12);
Posterior(1) = str2num(Coordinates{2});
Posterior(2) = str2num(Coordinates{3});

if isfile('embryo_mask.mat')
    load('embryo_mask.mat')
    Stats_e = regionprops(logical(embryoI), {'Area','Centroid','Orientation','MajorAxisLength','MinorAxisLength','PixelList','PixelIdxList'});
else
    % Filter out small objects
    minArea = 20 * 40 / pxSize^2;
    maxArea = 30 * 55 / pxSize^2;

    Stats_e = regionprops(logical(embryoI), {'Area','Centroid','Orientation','MajorAxisLength','MinorAxisLength','PixelList','PixelIdxList'});
    if isempty(Stats_e)
        error('No embryo object found.');
    end
    [~, ind] = sort([Stats_e.Area], 'descend');
    Stats_e = Stats_e(ind);
    allind = 1:size(Stats_e,1);

    % Initialize variables to keep track of the closest object and its distance.
    closestObject = [];
    shortestDistance = Inf;  % Initialize with a large value.
    % Iterate through the objects
    % Number of points to sample from the object's outline
    objectFound = false;
    numPoints = 100; % Adjust as needed
    for i = 1:length(Stats_e)
        % Get the object's area.
        area = Stats_e(i).Area;
        % Check if the object's area is within the desired range
        if area >= minArea && area < maxArea
            % Object with desired area found
            objectFound = true;
            % Get the object's pixel list.
            pixelList = Stats_e(i).PixelList;
            % Sample 'numPoints' points from the object's outline (randomly or evenly spaced)
            randIndices = randperm(size(pixelList, 1), numPoints);
            sampledPoints = pixelList(randIndices, :);
            % Calculate the distances from the sampled points to the posterior coordinates.
            distances = sqrt((sampledPoints(:, 1) - Posterior(1)).^2 + ...
                (sampledPoints(:, 2) - Posterior(2)).^2);
            % Find the minimum distance among the sampled points
            minPointDistance = min(distances);
            % If this object's minimum distance is shorter than the current shortest distance, update the closest object and shortest distance.
            if minPointDistance < shortestDistance
                closestObject = i;
                shortestDistance = minPointDistance;
            end
        end
    end

    % If no object with desired area was found or distance to P point > 5 um, prompt the user to define the object manually
    if ~objectFound || shortestDistance*pxSize > 5
        if ~objectFound && Stats_e(1).Area < minArea
            roiwindow = CROIEditor_CE(Ifilt);
            waitfor(roiwindow, 'roi');
            if ~isvalid(roiwindow)
                disp('You closed ROI window without applying ROI')
                return
            end
            [~,labels,~] = roiwindow.getROIData;
            delete(roiwindow);
            AppliedMask = (labels >= 1); embryoI = AppliedMask; embryoI = bwlabel(embryoI, 4);
        else
            roiwindow = CROIEditor_CE(embryoI);
            waitfor(roiwindow, 'roi');
            if ~isvalid(roiwindow)
                disp('You closed ROI window without applying ROI')
                return
            end
            [~,labels,~] = roiwindow.getROIData;
            delete(roiwindow);
            AppliedMask = (labels >= 1); embryoI = AppliedMask.*embryoI; embryoI = bwlabel(embryoI, 4);
        end
        save('embryo_mask.mat', 'embryoI')
        Stats_e = regionprops(logical(embryoI), {'Area','Centroid','Orientation','MajorAxisLength','MinorAxisLength','PixelList','PixelIdxList'});
    else
        % delete other objects from mask
        del = ismember(1:numel(allind),closestObject);
        delind = find(~del);
        l_delind = length(delind);
        for n = 1:l_delind
            embryoI(Stats_e(delind(n)).PixelIdxList) = 0;
        end
        % save('embryo_mask.mat', 'embryoI')
        % Select object minimum distance to embryo posterior coordinates
        Stats_e = Stats_e(closestObject);
    end
end

% figure(); hold on; imagesc(embryoI); axis image
% scatter(Posterior(1), Posterior(2), 'r')
% scatter(Stats_e.Centroid(1), Stats_e.Centroid(2), 'r')

% Ellipse fit - calculate the ellipse line
theta = linspace(0,2*pi);
col = (Stats_e.MajorAxisLength/2)*cos(theta);
row = (Stats_e.MinorAxisLength/2)*sin(theta);
M = makehgtform('translate',[Stats_e.Centroid, 0],'zrotate',deg2rad(-1*Stats_e.Orientation));
D = M*[col;row;zeros(1,numel(row));ones(1,numel(row))];
% Visualize the result
% plot(D(1,:),D(2,:),'r','LineWidth',0.5)

hlen = Stats_e.MajorAxisLength/2;
xCentre = Stats_e.Centroid(1);
yCentre = Stats_e.Centroid(2);
cosOrient = cosd(Stats_e.Orientation); 
sinOrient = sind(Stats_e.Orientation);
xcoord_embryo = xCentre + hlen * [cosOrient -cosOrient];
ycoord_embryo = yCentre + hlen * [-sinOrient sinOrient];
% line(xcoord_embryo, ycoord_embryo, 'Color','red');

% Calculate the boundary of the region
boundary = bwboundaries(embryoI); % Replace your_binary_image with your actual binary image
% Select the boundary that corresponds to your region
% You can use the region's centroid to determine which boundary to select
centroid = Stats_e.Centroid; % Replace Stats_e with your actual region properties
distances_to_centroid = cellfun(@(x) norm(x - centroid), boundary);
[~, selected_boundary_idx] = min(distances_to_centroid);
% Extract the boundary coordinates
embryo_perimeter = fliplr(boundary{selected_boundary_idx});
% Plot the embryo perimeter
% plot(embryo_perimeter(:,1), embryo_perimeter(:,2), 'g', 'LineWidth', 2); 

end