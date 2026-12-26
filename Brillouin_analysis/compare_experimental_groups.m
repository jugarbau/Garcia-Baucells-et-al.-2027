function [results, posthoc] = compare_experimental_groups(data_matrix, group_names, alpha, min_samples_norm, min_samples_var)
% COMPARE_EXPERIMENTAL_GROUPS Statistical comparison of experimental groups
% Uses only ANOVA or Kruskal-Wallis 

% Set defaults if not provided
if nargin < 3 || isempty(alpha), alpha = 0.05; end
if nargin < 4 || isempty(min_samples_norm), min_samples_norm = 4; end
if nargin < 5 || isempty(min_samples_var), min_samples_var = 2; end

%% 1. Normality check
normality_results = table();
num_groups = size(data_matrix, 2);

for i = 1:num_groups
    group_data = data_matrix(:,i);
    group_data = group_data(~isnan(group_data));
    n = length(group_data);
    
    % Initialize defaults
    p_value = NaN;
    is_normal = false;
    test_performed = 'Not enough data';
    
    if n >= min_samples_norm
        try
            [~, p_value] = lillietest(group_data);
            is_normal = p_value >= alpha;
            test_performed = 'Lilliefors';
        catch
            test_performed = 'Test failed';
        end
    elseif n > 0
        test_performed = 'Visual check';
    end
    
    normality_results = [normality_results; 
        table(string(group_names{i}), n, p_value, is_normal, string(test_performed),...
        'VariableNames', {'Group','N','p_value','Normal','TestUsed'})];
end

%% 2. Prepare valid data
valid_groups = find(normality_results.N > 0);
valid_data = [];
valid_labels = [];

for i = 1:length(valid_groups)
    g = valid_groups(i);
    group_data = data_matrix(:,g);
    group_data = group_data(~isnan(group_data));
    valid_data = [valid_data; group_data];
    valid_labels = [valid_labels; repmat(g, length(group_data), 1)];
end

%% 3. Variance test
groups_for_variance = find(normality_results.N >= min_samples_var);
equal_var = false; % Conservative default
var_test_performed = false;
p_levene = NaN; % Initialize p_levene

if length(groups_for_variance) >= 2
    variance_data = [];
    variance_labels = [];
    
    for i = 1:length(groups_for_variance)
        g = groups_for_variance(i);
        group_data = data_matrix(:,g);
        group_data = group_data(~isnan(group_data));
        variance_data = [variance_data; group_data];
        variance_labels = [variance_labels; repmat(g, length(group_data), 1)];
    end
    
    try
        [p_levene, ~] = vartestn(variance_data, variance_labels, 'TestType', 'LeveneAbsolute', 'Display', 'off');
        equal_var = p_levene > alpha;
        var_test_performed = true;
    catch
        warning('Variance test failed');
    end
else
    warning('Insufficient groups (%d) for variance test - using conservative default', length(groups_for_variance));
end

%% 4. Main test selection 
if length(valid_groups) < 2
    error('Need at least 2 groups with data');
end

groups_with_normal_data = find(normality_results.N >= min_samples_norm);
all_normal = all(normality_results.Normal(groups_with_normal_data));

if all_normal && equal_var
    % Standard ANOVA
    [p_main, ~, stats] = anova1(valid_data, valid_labels, 'off');
    test_used = 'ANOVA';
    posthoc_type = 'tukey-kramer';
else
    % Non-normal data or unequal variances -> Kruskal-Wallis
    [p_main, ~, stats] = kruskalwallis(valid_data, valid_labels, 'off');
    test_used = 'Kruskal-Wallis';
    posthoc_type = 'bonferroni'; % Using Bonferroni instead of Dunn-Sidak for simplicity
end

%% 5. Prepare outputs
results = table();
results.TestUsed = {test_used};
results.p_value = p_main;
results.Significant = p_main < alpha;
results.AllNormal = all_normal;
results.EqualVariance = equal_var;
if all_normal && equal_var
    reason = 'data was normal with equal variances';
else
    reason = 'data was non-normal or had unequal variances';
end
results.Details = {sprintf('Used %s because %s', test_used, reason)};

%% 6. Post-hoc analysis if significant
posthoc = table();
if p_main < alpha && length(valid_groups) > 2
    try
        [c, ~, ~, gnames] = multcompare(stats, 'CType', posthoc_type, 'Display', 'off');
        
        posthoc = array2table(c, 'VariableNames', ...
            {'Group1_Idx','Group2_Idx','Lower_CI','Diff','Upper_CI','p_value'});
        posthoc.Group1 = group_names(valid_groups(posthoc.Group1_Idx))';
        posthoc.Group2 = group_names(valid_groups(posthoc.Group2_Idx))';
        
    catch ME
        warning('Post-hoc failed: %s', ME.message);
    end
end

%% Display summary
fprintf('\n=== Statistical Analysis Results ===\n');
disp(normality_results);
fprintf('\nLevene''s test for equal variances: ');
if var_test_performed
    fprintf('p = %.4f (%s variances)\n', p_levene, iff(equal_var, 'equal', 'unequal'));
else
    fprintf('Not performed (insufficient groups)\n');
end
fprintf('\nSelected test: %s\n', test_used);
fprintf('Reason: %s\n', results.Details{1});
fprintf('p-value: %.4f\n', p_main);

if ~isempty(posthoc)
    fprintf('\nPost-hoc comparisons (%s):\n', posthoc_type);
    disp(posthoc(:, {'Group1','Group2','Diff','p_value'}));
end

%% Helper function
function y = iff(condition, true_val, false_val)
    if condition
        y = true_val;
    else
        y = false_val;
    end
end
end