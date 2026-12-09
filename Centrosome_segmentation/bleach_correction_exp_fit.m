function bleach_correction_exp_fit(SeqString, NSequences, NZSteps)

% Get current directory and locate folder
FolderPath = cd;
DirOutput = dir(strcat(FolderPath, '/', SeqString));
FileNames = {DirOutput.name}';

% Initialize tracking variables
norm_factor_history = nan(1, NSequences);
prev_trend_end = nan(1, NSequences);
prev_length_trend = nan(1, NSequences);
is_long_sequence = false(1, NSequences); % Track which sequences are long enough

for i = 1:NSequences
    cd(strcat(FolderPath, '/', FileNames{i}));

    % Check if 'bleach_corr_factor.mat' already exists
    if exist(strcat(FolderPath, '/', FileNames{i}, '/', 'bleach_corr_factor.mat'), 'file') == 2
        % If file exists, skip to the next sequence
        disp(['Skipping Sequence ', num2str(i), ' as bleach_corr_factor.mat already exists.']);
        
        % Load existing normalization factor if available
        try
            load('bleach_corr_factor.mat', 'norm_factor');
            norm_factor_history(i) = norm_factor;
        catch
            norm_factor_history(i) = nan;
        end
        
        % Try to get trend information from the movie
        try
            load('movie.mat', 'mean_Movie_wo_Bkg');
            trend_line_original = movmean(mean(mean_Movie_wo_Bkg, 1, 'omitnan'), 5, 'omitnan');
            prev_trend_end(i) = trend_line_original(end);
            prev_length_trend(i) = length(trend_line_original);
            is_long_sequence(i) = (length(trend_line_original) >= 3); % Mark if long sequence
        catch
            % If we can't load, keep previous values
            prev_length_trend(i) = nan;
            is_long_sequence(i) = false;
        end
        
        cd ..
        continue;
    end

    load('movie.mat', 'mean_Movie_wo_Bkg');

    % Calculate mean trend over time
    trend_line_original = movmean(mean(mean_Movie_wo_Bkg, 1, 'omitnan'), 5, 'omitnan');
    time = 1:length(trend_line_original); % Time points

    % Check if there are fewer than 3 time points
    if length(trend_line_original) < 3
        disp(['Skipping exponential fit for Sequence ', num2str(i), ' due to insufficient timepoints.']);
        
        % For short sequences, we need to determine the appropriate normalization factor
        if i == 1
            norm_factor = trend_line_original(1);
            corr_factor = ones(size(trend_line_original)); % No photobleaching correction for first sequence
        else
            norm_factor = trend_line_original(1); % Default to current sequence's first value
            corr_factor = ones(size(trend_line_original)); % Default no correction
            inherited_norm_factor = false;

            % Backtrack to find the most recent valid normalization factor
            for j = i-1:-1:1
                if ~isnan(norm_factor_history(j)) && is_long_sequence(j) && ~isnan(prev_trend_end(j))
                    recent_long_trend_end = prev_trend_end(j);

                    % Check if we should inherit the normalization factor
                    intensity_change_acceptable = (abs(recent_long_trend_end - trend_line_original(1)) / recent_long_trend_end < 0.1) || (trend_line_original(1) <= recent_long_trend_end);
                    was_long_enough = prev_length_trend(j) >= 8;

                    if intensity_change_acceptable && was_long_enough
                        norm_factor = norm_factor_history(j);
                        disp(['Using inherited normalization factor from Sequence ', num2str(j), ' for Sequence ', num2str(i)]);

                        % Since we can't fit exponential, use constant correction
                        % Try to load the correction factors from the previous long sequence
                        try
                            prev_sequence_path = strcat(FolderPath, '/', FileNames{j}, '/', 'bleach_corr_factor.mat');
                            load(prev_sequence_path, 'corr_factor');
                            
                            % Use the last correction factor from the previous sequence
                            last_corr_factor = corr_factor(end);
                            corr_factor = last_corr_factor * ones(size(trend_line_original));
                            disp(['Using last correction factor (', num2str(last_corr_factor), ') from Sequence ', num2str(j)]);
                            
                        catch
                            % Fallback: if we can't load, use constant correction based on intensity trend
                            disp(['Could not load correction factors from Sequence ', num2str(j), '. Using intensity-based fallback.']);
                            mean_intensity_short = mean(trend_line_original, 'omitnan');
                            constant_correction = norm_factor / mean_intensity_short;
                            corr_factor = constant_correction * ones(size(trend_line_original));
                        end
                        
                        inherited_norm_factor = true;
                        break; % Found a suitable sequence, no need to continue backtracking
                    end
                end
            end
            if ~inherited_norm_factor
                disp(['Short Sequence ', num2str(i), ' shows large intensity change from previous long sequence or no suitable sequence found. No correction applied.']);
            end
        end
    
        save('bleach_corr_factor.mat', 'corr_factor', 'norm_factor');
        
        % Update tracking variables for short sequences too!
        norm_factor_history(i) = norm_factor;
        prev_trend_end(i) = trend_line_original(end);
        prev_length_trend(i) = length(trend_line_original);
        is_long_sequence(i) = false; % Mark as short sequence
        
        cd ..
        continue;
    end

    % Fit exponential decay: y = a * exp(b * x) + c
    [exp_fit, gof] = fit(time', trend_line_original', 'a*exp(b*x)+c', ...
    'StartPoint', [max(trend_line_original), -0.01, min(trend_line_original)], ...
    'Lower', [0, -Inf, 0], 'Upper', [Inf, 0, max(trend_line_original)]);

    R_squared = gof.rsquare; % Coefficient of determination
    RMSE = gof.rmse;         % Root mean square error

    fit_curve = exp_fit.a * exp(exp_fit.b * time) + exp_fit.c;

    % Determine normalization factor
    if i > 1
        norm_factor = trend_line_original(1);
        % Backtracking
        for j = i-1:-1:1
            if ~isnan(norm_factor_history(j)) && is_long_sequence(j) && ~isnan(prev_trend_end(j))
                % Get the most recent long sequence's end value for intensity comparison
                recent_long_trend_end = prev_trend_end(j);

                % Check if we should inherit the normalization factor
                intensity_change_acceptable = (abs(recent_long_trend_end - trend_line_original(1)) / recent_long_trend_end < 0.1) || (trend_line_original(1) <= recent_long_trend_end);
                was_long_enough = prev_length_trend(j) >= 8;

                if intensity_change_acceptable && was_long_enough
                    norm_factor = norm_factor_history(j);
                    disp(['Using inherited normalization factor from Sequence ', num2str(j), ' for Sequence ', num2str(i)]);
                    break;
                end
            end
        end
    else
        norm_factor = trend_line_original(1);
    end

    % Apply correction
    corr_factor = norm_factor ./ fit_curve;
    corrected_Movie = mean_Movie_wo_Bkg .* corr_factor; 
    % Calculate trend line for corrected data
    trend_line_corrected = movmean(mean(corrected_Movie, 1, 'omitnan'), 5, 'omitnan');

    % Plot the trend line and the fit
    figure; hold on;
    for j = 1:NZSteps
        plot(mean_Movie_wo_Bkg(j,:), 'Color', [1, 0, 0, 0.4])
    end
    l1 = plot(time, trend_line_original, 'r', 'LineWidth', 2, 'Color', [1, 0, 0, 0.4], 'DisplayName','Trend line original');
    hold on;
    l2 = plot(time, fit_curve, 'r', 'LineWidth', 2, 'DisplayName','Exponential fit ');
    title(['Exponential Fit for Sequence ', num2str(i)]);
    xlabel('Frame');
    ylabel('Fluorescence Intensity');
    grid on;

    % Plot corrected data
    hold on
    for j = 1:NZSteps
        plot(corrected_Movie(j,:), 'Color', [0, 0, 1, 0.4])
    end
    l3 = plot(time, trend_line_corrected, 'r', 'LineWidth', 2, 'Color', [0, 0, 1, 0.4], 'DisplayName','Trend line corrected');
    legend([l1, l2, l3]); legend box off;

    % Display goodness-of-fit metrics in the plot
    text(0.1 * max(time), 0.9 * max(trend_line_original), ...
        sprintf('R^2: %.4f\nRMSE: %.4f', R_squared, RMSE), ...
        'FontSize', 12, 'BackgroundColor', 'white', 'EdgeColor', 'black');

    % Pause execution until user interacts with the figure
    disp('Press a key or click on the figure to proceed...');
    w = waitforbuttonpress;
    if w == 0
        disp('Mouse click detected.');
    else
        disp('Key press detected.');
    end
    disp('Done!');
      
    % Store normalization factor for future sequences
    norm_factor_history(i) = norm_factor;
    prev_trend_end(i) = trend_line_original(end);
    prev_length_trend(i) = length(trend_line_original);
    is_long_sequence(i) = true; % Mark as long sequence

    save('bleach_corr_factor.mat', 'corr_factor', 'norm_factor');
    cd ..
end