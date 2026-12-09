function [RadiusRProfile, I_total, MeanConcI_mirrored] = estimate_radius_from_radial_profile(Image, RegionStats, pxSize, c_step, maxRadius)

% Extract centroid and orientation parameters
a = RegionStats.Centroid(1);
b = RegionStats.Centroid(2);
theta = deg2rad(RegionStats.Orientation);
majorAxisLength = RegionStats.MajorAxisLength;
minorAxisLength = RegionStats.MinorAxisLength;

% Create a grid of coordinates
[X, Y] = meshgrid(1:size(Image, 2), 1:size(Image, 1));

% Shift coordinates to the centroid
X_shifted = X - a;
Y_shifted = Y - b;

% Rotate coordinates to align with the ellipse's major/minor axes
X_rot = X_shifted * cos(theta) + Y_shifted * sin(theta);
Y_rot = -X_shifted * sin(theta) + Y_shifted * cos(theta);

% Compute the elliptical radius (re-scaled for better differentiation)
EllipticalRadius = sqrt((X_rot / (majorAxisLength / 2)).^2 + (Y_rot / (minorAxisLength / 2)).^2) * (majorAxisLength / 2);

% Define the range of radii (precise step size)
R = 0.1:c_step:maxRadius;  % Start small to avoid capturing the whole structure at once

% Preallocate array for mean intensity in each ring
MeanConcI = nan(1, length(R));

% Loop through each radius to calculate mean intensity
for r = 1:length(R)
    % Create a logical mask for the current elliptical ring
    if r == 1
        RingMask = (EllipticalRadius <= R(r));  % Smaller initial region
    else
        RingMask = (EllipticalRadius > R(r-1)) & (EllipticalRadius <= R(r));
    end

    % Ensure logical mask
    RingMask = logical(RingMask);

    % Extract intensities within the ring
    RingIntensities = Image(RingMask);

    % Debugging visualization (optional)
    %     figure;
    %     imagesc(RingMask); axis image; title(['Ring ' num2str(r)]);

    % Calculate mean intensity, avoiding NaN issues
    MeanConcI(r) = mean(RingIntensities, 'omitnan');
end

% Remove NaNs before fitting
validIdx = ~isnan(MeanConcI);
R_valid = R(validIdx);
MeanConcI_valid = MeanConcI(validIdx);

% Ensure enough points for fitting
if numel(R_valid) < 3
    error('Not enough valid data points for fitting.');
end

% Mirror the radial profile to enforce symmetry
R_mirrored = [-flip(R_valid), R_valid]; % Reflect the radius values
MeanConcI_mirrored = [flip(MeanConcI_valid), MeanConcI_valid]; % Reflect intensity profile
A_initial = 100; 

% Fit a Gaussian to the mirrored profile
gaussianFit = fittype('A * exp(-(x - r0)^2 / (2 * sigma^2))', 'independent', 'x');
fitOptions = fitoptions('Method', 'NonlinearLeastSquares', ...
    'StartPoint', [A_initial, 0, 15], ...
    'Lower', [0, -Inf, 0], 'Upper', [Inf, Inf, Inf]);

[fitResult, ~] = fit(R_mirrored(:), MeanConcI_mirrored(:), gaussianFit, fitOptions);

% Extract sigma and compute FWHM
sigma_pixels = fitResult.sigma;
FWHM_pixels = 2.355 * sigma_pixels;
RadiusRProfile = (FWHM_pixels / 2) * pxSize; % Convert to microns

% Extract fitted parameters
I0 = fitResult.A;
sigma = fitResult.sigma;

% Compute total integrated intensity
I_total = 4 * pi * I0 * (sigma^3) * (sqrt(pi) / sqrt(2));

% Force even length by trimming if necessary
if length(R_valid) > maxRadius-1
    MeanConcI_mirrored = MeanConcI_mirrored(2:end-1);
end

% % Plot results
% figure;
% plot(R_mirrored, MeanConcI_mirrored, 'bo-', 'LineWidth', 1.5); hold on;
% plot(fitResult, 'r-');
% xlabel('Radius (pixels)');
% ylabel('Mean Intensity');
% title('Radial Intensity Profile with Gaussian Fit');
% legend('Mirrored Data', 'Gaussian Fit');
% grid on; 

%% Concentric circles
% % Define the range of radii (concentric rings)
% R = 1:c_step:maxRadius; % Radii of concentric rings
% 
% % Precompute the distance from the centroid for all pixels
% [X, Y] = meshgrid(1:size(Image, 2), 1:size(Image, 1));
% DistFromCenter = sqrt((X - a).^2 + (Y - b).^2);
% 
% % Preallocate array for mean intensity in each ring
% MeanConcI = nan(1, length(R));
% 
% % Loop through each radius to calculate mean intensity
% for r = 1:length(R)
%     % Create a mask for the current ring
%     if r == 1
%         RingMask = DistFromCenter <= R(r); % Innermost circle
%     else
%         RingMask = DistFromCenter > R(r-1) & DistFromCenter <= R(r); % Concentric ring
%     end
% 
%     % Extract intensities within the ring
%     RingIntensities = Image(RingMask);
% 
%     % Calculate mean intensity for the ring
%     MeanConcI(r) = mean(RingIntensities, 'omitnan');
% end
% 
% % Fit a Gaussian to the radial intensity profile
% % Gaussian function: I(r) = A * exp(-(r - r0)^2 / (2 * sigma^2))
% gaussianFit = fittype('A * exp(-(x - r0)^2 / (2 * sigma^2))', 'independent', 'x');
% [maxI, maxIdx] = max(MeanConcI); % Find the peak intensity index
% r0_guess = R(maxIdx);
% A_guess = maxI;
% fitOptions = fitoptions('Method', 'NonlinearLeastSquares', ...
%     'StartPoint', [A_guess, r0_guess, 10]); % Initial guesses for A, r0, sigma
% [fitResult, ~] = fit(R(:), MeanConcI(:), gaussianFit, fitOptions);
% 
% % Extract sigma (radius in pixels)
% sigma_pixels = fitResult.sigma;
% 
% % Convert sigma to a more representative radius using FWHM
% FWHM_pixels = 2.355 * sigma_pixels;
% 
% % Convert to microns
% RadiusRProfile = (FWHM_pixels/2) * pxSize; % Radius = FWHM / 2
% 
% % Optional: Plot the radial intensity profile and Gaussian fit
% figure;
% plot(R, MeanConcI, 'bo-', 'LineWidth', 1.5);
% hold on;
% plot(fitResult, 'r-');
% xlabel('Radius (pixels)');
% ylabel('Mean Intensity');
% title('Radial Intensity Profile with Gaussian Fit');
% legend('Data', 'Gaussian Fit');
% grid on;

end