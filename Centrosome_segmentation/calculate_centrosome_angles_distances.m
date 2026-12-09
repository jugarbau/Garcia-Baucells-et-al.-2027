function [centrosomeToAPAngle, centrosomeToAPDistance, centrosomeDistToCortex, atan_cs] = calculate_centrosome_angles_distances(RegionStats, embryo_perimeter, xcoord_embryo, ycoord_embryo, pxSize, fig_str)
if strcmp(fig_str, 'on')
    figure(1);
else
    figure('Visible', 'off'); % Create a hidden figure
end

% Extract relevant values from RegionStats
hlen = RegionStats.MajorAxisLength / 2;
xCentre = RegionStats.Centroid(1);
yCentre = RegionStats.Centroid(2);
cosOrient = cosd(RegionStats.Orientation);
sinOrient = sind(RegionStats.Orientation);

% Coordinates for plotting the centrosome
xcoord_cs = xCentre + hlen * [cosOrient -cosOrient];
ycoord_cs = yCentre + hlen * [-sinOrient sinOrient];
line(xcoord_cs, ycoord_cs, 'Color', 'red'); hold on; % plot(embryo_perimeter(:,1), embryo_perimeter(:,2), 'g', 'LineWidth', 2)

% Angle calculation (atan between the two red points)
atan_cs = atan((ycoord_cs(2) - ycoord_cs(1)) / (xcoord_cs(2) - xcoord_cs(1)));

% Project centrosome onto the line connecting the embryo coordinates
pt = RegionStats.Centroid;
v1 = [xcoord_embryo(1); ycoord_embryo(1)];
v2 = [xcoord_embryo(2); ycoord_embryo(2)];
slope = (v2(2) - v1(2)) / (v2(1) - v1(1));
intercept = v1(2) - slope * v1(1);
x_proj = (pt(1) + slope * pt(2) - slope * intercept) / (1 + slope^2);
y_proj = slope * x_proj + intercept;
projected_point = [x_proj; y_proj];

% Calculate the direction of the line for extending it
direction_line = (v2 - v1) / norm(v2 - v1);
extension_length = 100;  % Adjust as needed
extended_v1 = v1 - extension_length * direction_line;
extended_v2 = v2 + extension_length * direction_line;

% Find intersection points with the embryo perimeter
intersection_point_1 = [];
intersection_point_2 = [];
for p = 1:size(embryo_perimeter, 1) - 1
    segment_start = embryo_perimeter(p, :);
    segment_end = embryo_perimeter(p + 1, :);
    % Calculate the intersection point between the line defined by v1
    % and v2 and the current segment of the perimeter
    [x_intersection, y_intersection] = polyxpoly([extended_v1(1), extended_v2(1)], [extended_v1(2), extended_v2(2)], [segment_start(1), segment_end(1)], [segment_start(2), segment_end(2)]);
    % Check if there is an intersection point (it's empty if there's no intersection)
    if ~isempty(x_intersection) && ~isempty(y_intersection)
        if isempty(intersection_point_1)
            intersection_point_1 = [x_intersection(1), y_intersection(1)];
        else
            intersection_point_2 = [x_intersection(1), y_intersection(1)];
            break; % Exit the loop once both intersection points are found
        end
    end
end

% Calculate distances to the two intersection points
distance_1 = norm(projected_point' - intersection_point_1);
distance_2 = norm(projected_point' - intersection_point_2);

% Determine the closest intersection point
if distance_1 < distance_2
    shortest_distance = distance_1;
else
    shortest_distance = distance_2;
end

% Calculate angles and distances
centrosomeToAPAngle = wrapTo180((atan_cs - atan((ycoord_embryo(2) - ycoord_embryo(1)) / (xcoord_embryo(2) - xcoord_embryo(1)))) * 180 / pi);
centrosomeToAPDistance = point_to_line_distance(pt, v1, v2) * pxSize;
centrosomeDistToCortex = shortest_distance * pxSize;

% scatter(intersection_point_1(1), intersection_point_1(2), 'r')
% scatter(intersection_point_2(1), intersection_point_2(2), 'r')
% scatter(projected_point(1), projected_point(2), 'm')
end
