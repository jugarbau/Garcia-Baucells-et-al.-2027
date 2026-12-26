% Loads Celegans_all_samples.mat and plots mean Brillouin shift for
% centrosomes and chromosomes across cell cycle stages.
%   - Pre-2024 stages: pro / meta / ana / telo
%   - 2024+ stages:    one-cell vs two-cell (meta_one / meta_two)
% Uses compare_experimental_groups(data, group_names) for the posthoc tests.

close all
clear
clc

path = '/Users/julia/Desktop/Julia - C.elegans paper/TIFF';
addpath(fullfile(path, 'internal functions'));
load('Celegans_all_samples.mat');
lambda_corr = 660/532;

%% Helpers
% Collect the per-sample mean shift for one category & region.
% For centrosomes, each sample may contribute 1 or 2 values (MeanCsShift(1:2));
% for chromosomes / cytoplasm there is a single value per sample.

%% Pre-2024: pro / meta / ana / telo
stages_pre = {'pro', 'meta', 'ana', 'telo'};
labels_pre = {'Prometaphase', 'Metaphase', 'Anaphase', 'Telophase'};

delta_cs_per_stage  = cell(1, numel(stages_pre));
delta_chr_per_stage = cell(1, numel(stages_pre));

for k = 1:numel(stages_pre)
    stage = stages_pre{k};
    deltas = calculate_deltas(categorizedData, stage);

    cs_vals  = [];
    chr_vals = [];
    for n = 1:numel(deltas)
        cs_vals  = [cs_vals;  deltas(n).Cs_Cytopl(:)];  %#ok<AGROW>
        chr_vals = [chr_vals; deltas(n).Chr_Cytopl(:)]; %#ok<AGROW>
    end

    delta_cs_per_stage{k}  = cs_vals;
    delta_chr_per_stage{k} = chr_vals;
end

% Pad all stages to a common length
max_len = 0;
for k = 1:numel(stages_pre)
    max_len = max([max_len; numel(delta_cs_per_stage{k}); numel(delta_chr_per_stage{k})]);
end

for k = 1:numel(stages_pre)
    v = delta_cs_per_stage{k};
    delta_cs_per_stage{k} = [v; nan(max_len - numel(v), 1)];
    v = delta_chr_per_stage{k};
    delta_chr_per_stage{k} = [v; nan(max_len - numel(v), 1)];
end

delta_cs  = [delta_cs_per_stage{:}];
delta_chr = [delta_chr_per_stage{:}];

% Colours
clrs_cs  = [ 34 94 168;   ...
             65 182 196;  ...
            161 218 180;  ...
            255 255 204] / 255;
clrs_chr = [204 76   2;   ...
            254 153  41;  ...
            254 217 142;  ...
            255 255 212] / 255;

%% Centrosomes figure
figure('Name', 'Centrosomes delta Brillouin shift'); hold on
point_settings    = {'MarkerEdgeColor', [0 0 0], 'MarkerFaceColor', clrs_cs, ...
                     'PointSize', 100, 'LineWidth', 0.1};
whiskers_settings = {'Whiskers', 'none'};
plot_settings     = [point_settings whiskers_settings];
UnivarScatter(delta_cs, plot_settings{:}, 'Width', 0.3);
ylabel('{\it\Delta}Brillouin shift [GHz]');
box on; set(gca, 'FontSize', 16, 'LineWidth', 1.5);

h = boxplot(delta_cs, 'Colors', 'k', 'Symbol', '', 'Widths', 0.6);
lines_h = findobj(h, 'type', 'line');
set(lines_h, 'LineWidth', 1);
set(findobj(gca, 'type', 'line', 'Tag', 'Median'), 'Color', 'r', 'LineWidth', 1.5);

names = {'Prometaphase', 'Metaphase', 'Anaphase', 'Telophase'};
set(gca, 'xtick', 1:4, 'xticklabel', names);
yline(0, '--r', 'LineWidth', 1.2);
ylim([-0.1, 0.35]);

[results_cs, posthoc_cs] = compare_experimental_groups(delta_cs, labels_pre);

%% Chromosomes figure
figure('Name', 'Chromosomes delta Brillouin shift'); hold on
point_settings    = {'MarkerEdgeColor', [0 0 0], 'MarkerFaceColor', clrs_chr, ...
                     'PointSize', 100, 'LineWidth', 0.1};
whiskers_settings = {'Whiskers', 'none'};
plot_settings     = [point_settings whiskers_settings];
UnivarScatter(delta_chr, plot_settings{:}, 'Width', 0.3);
ylabel('{\it\Delta}Brillouin shift [GHz]');

box on; set(gca, 'FontSize', 16, 'LineWidth', 1.5);

h = boxplot(delta_chr, 'Colors', 'k', 'Symbol', '', 'Widths', 0.6);
lines_h = findobj(h, 'type', 'line');
set(lines_h, 'LineWidth', 1);
set(findobj(gca, 'type', 'line', 'Tag', 'Median'), 'Color', 'r', 'LineWidth', 1.5);

set(gca, 'xtick', 1:4, 'xticklabel', names);
yline(0, '--r', 'LineWidth', 1.2);
ylim([-0.1, 0.35]);

[results_chr, posthoc_chr] = compare_experimental_groups(delta_chr, labels_pre);

%% 2024+: meta_one vs meta_two
color1 = [0, 0.5, 1];
color2 = [0.8, 0.8, 0];

saturationFactorDark  = 1.2;
saturationFactorLight = 0.4;

color1_dark  = adjustSaturation(color1, saturationFactorDark);
color1_light = adjustSaturation(color1, saturationFactorLight);
color2_dark  = adjustSaturation(color2, saturationFactorDark);
color2_light = adjustSaturation(color2, saturationFactorLight);

% deltas for meta_one and meta_two
deltas_meta_one = calculate_deltas(categorizedData, 'meta_one');
deltas_meta_two = calculate_deltas(categorizedData, 'meta_two');

% Flatten each delta struct into two vectors
delta_Cs_Cytopl_one  = [];
delta_Chr_Cytopl_one = [];
for n = 1:numel(deltas_meta_one)
    delta_Cs_Cytopl_one  = [delta_Cs_Cytopl_one;  deltas_meta_one(n).Cs_Cytopl(:)];  %#ok<AGROW>
    delta_Chr_Cytopl_one = [delta_Chr_Cytopl_one; deltas_meta_one(n).Chr_Cytopl(:)]; %#ok<AGROW>
end

delta_Cs_Cytopl_two  = [];
delta_Chr_Cytopl_two = [];
for n = 1:numel(deltas_meta_two)
    delta_Cs_Cytopl_two  = [delta_Cs_Cytopl_two;  deltas_meta_two(n).Cs_Cytopl(:)];  %#ok<AGROW>
    delta_Chr_Cytopl_two = [delta_Chr_Cytopl_two; deltas_meta_two(n).Chr_Cytopl(:)]; %#ok<AGROW>
end

% Pad to the same length and apply lambda correction
max_len_one   = max(length(delta_Cs_Cytopl_one), length(delta_Chr_Cytopl_one));
max_len_two   = max(length(delta_Cs_Cytopl_two), length(delta_Chr_Cytopl_two));
max_total_len = max(max_len_one, max_len_two);

delta_Cs_Cytopl_one_pad  = [delta_Cs_Cytopl_one(:);  nan(max_total_len-length(delta_Cs_Cytopl_one),1)]  * lambda_corr;
delta_Chr_Cytopl_one_pad = [delta_Chr_Cytopl_one(:); nan(max_total_len-length(delta_Chr_Cytopl_one),1)] * lambda_corr;
delta_Cs_Cytopl_two_pad  = [delta_Cs_Cytopl_two(:);  nan(max_total_len-length(delta_Cs_Cytopl_two),1)]  * lambda_corr;
delta_Chr_Cytopl_two_pad = [delta_Chr_Cytopl_two(:); nan(max_total_len-length(delta_Chr_Cytopl_two),1)] * lambda_corr;

all_data = [delta_Cs_Cytopl_one_pad, delta_Chr_Cytopl_one_pad, ...
            delta_Cs_Cytopl_two_pad, delta_Chr_Cytopl_two_pad];
all_colors = [color1_dark; color1_light; color2_dark; color2_light];

figure('Name', 'Combined Metaphase Delta Brillouin shift');
hold on;
point_settings = {'MarkerEdgeColor',[0 0 0],'MarkerFaceColor', all_colors, 'PointSize', 100,'LineWidth', 0.1};
whiskers_settings = {'Whiskers','none'};
plot_settings = [point_settings whiskers_settings];
UnivarScatter(all_data, plot_settings{:}, 'Width', 0.3); hold on

h = boxplot(all_data, 'Colors', 'k', 'Symbol', '', 'Widths', 0.6);
lines_h = findobj(h, 'type', 'line');
set(lines_h, 'LineWidth', 1);
set(findobj(gca, 'type', 'line', 'Tag', 'Median'), 'Color', 'r', 'LineWidth', 1.5);

ylabel('Brillouin shift [GHz]'); box on; set(gca,'FontSize', 19, 'Linewidth', 1.5);
names = {'Centrosome','Chromosome','Centrosome', 'Chromosome'};
set(gca,'xtick',1:4,'xticklabel',names)
a = gca; a.XTickLabel = names;
ylim([-0.1, 0.35])
yline(0, '--r', 'Linewidth', 1.2)
legend({'One-cell', '', 'Two-cell'}); legend box off
box on; set(gca,'FontSize', 16, 'Linewidth', 1.5);

[results, posthoc] = compare_experimental_groups(all_data, names);

%% Local functions
function deltas = calculate_deltas(data, stage)
% Per-sample delta: centrosome (1 or 2 values) minus cytoplasm, and
% chromosome minus cytoplasm. One entry per sample in data.(stage).
    S = data.(stage);
    deltas = struct('Cs_Cytopl', {}, 'Chr_Cytopl', {});
    for n = 1:numel(S)
        cs = S(n).MeanCsShift;
        cs = cs(~isnan(cs));
        deltas(n).Cs_Cytopl  = cs - S(n).MeanCytoplShift;
        deltas(n).Chr_Cytopl = S(n).MeanChrShift - S(n).MeanCytoplShift;
    end
end