function [closest_points, num_rows] = find_closest_points(Seq2D, Posterior)
% Initialize arrays to store results
num_rows = size(Seq2D.Centroid_X, 1);
closest_points = zeros(num_rows, 1);
distances = zeros(num_rows, 2); % Store distances for both points
ordered_distances = nan(num_rows, 2);

% Find the first available row with complete coordinates
first_complete_row = find(~isnan(Seq2D.Centroid_X(:, 1)) & ~isnan(Seq2D.Centroid_X(:, 2)), 1);

% If there are no complete rows, exit the function early
if isempty(first_complete_row)
    % If no complete row is found, return closest_points as zero and exit
    return;
end

% Iterate through each row
for i = first_complete_row:num_rows
    % Check if both points are available in the current row
    if ~isnan(Seq2D.Centroid_X(i, 1)) && ~isnan(Seq2D.Centroid_X(i, 2))
        % Calculate distances for both points
        P1 = [Seq2D.Centroid_X(i, 1), Seq2D.Centroid_Y(i, 1); Posterior];
        P2 = [Seq2D.Centroid_X(i, 2), Seq2D.Centroid_Y(i, 2); Posterior];

        distances(i, 1) = pdist(P1, 'euclidean');
        distances(i, 2) = pdist(P2, 'euclidean');

        % Determine which point is closer
        if distances(i, 1) < distances(i, 2)
            closest_points(i) = 1;
            ordered_distances(i,:) = [distances(i,1), distances(i,2)];
        else
            closest_points(i) = 2;
            ordered_distances(i,:) = [distances(i,2), distances(i,1)];
        end
    else
        % Skip rows with incomplete data
        continue;
    end
end

% Compute typical distances from centrosome 1 and 2
avg_dist1 = mean(ordered_distances(:, 1), 'omitnan');
avg_dist2 = mean(ordered_distances(:, 2), 'omitnan');

% Initialize list for single-centrosomes
single_centrosome = [];

% Check each row
for i = 1:num_rows
    has_centrosome1 = ~isnan(Seq2D.Centroid_X(i, 1));
    has_centrosome2 = ~isnan(Seq2D.Centroid_X(i, 2));

    % XOR operation: True when exactly one exists
    if has_centrosome1 ~= has_centrosome2
        single_centrosome = [single_centrosome; i];
    end
end

% Solve case for single centrosomes 
for i = single_centrosome
    % Get the single centrosome's coordinates
    if ~isnan(Seq2D.Centroid_X(i, 1))
        centrosome = [Seq2D.Centroid_X(i, 1), Seq2D.Centroid_Y(i, 1)];
    else
        centrosome = [Seq2D.Centroid_X(i, 2), Seq2D.Centroid_Y(i, 2)];
    end

    % Calculate its distance to Posterior
    dist = norm(centrosome - Posterior);

    % Classify based on which average distance it's closer to
    if abs(dist - avg_dist1) < abs(dist - avg_dist2)
        closest_points(i) = 1;
        ordered_distances(i, 1) = dist; % Store as centrosome1 distance
    else
        closest_points(i) = 2;
        ordered_distances(i, 2) = dist; % Store as centrosome2 distance
    end
end
end
