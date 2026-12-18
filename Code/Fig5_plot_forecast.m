
% Scenario 12762: waning enabled, initial range zeta = 750.

close all
clearvars
clc

%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
% PATHS
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%

PROJECT_ROOT = '';

RAW_FILE = fullfile(PROJECT_ROOT, ...
    'output','','','scenario_000012762_raw.mat');

POP_FILE = fullfile(PROJECT_ROOT,'Data','pop.mat');

FIGURE_DIR = fullfile(PROJECT_ROOT, ...
    'output','25%','wan_750','figures');

addpath(genpath(PROJECT_ROOT));

assert(isfile(RAW_FILE),'Raw file not found: %s',RAW_FILE);
assert(isfile(POP_FILE),'Population file not found: %s',POP_FILE);

if ~exist(FIGURE_DIR,'dir')
    mkdir(FIGURE_DIR);
end

%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
% LOAD DATA
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%

population_data = load(POP_FILE,'pop');
raw_data = load(RAW_FILE, ...
    'inf_temp','hos_temp','scenario_index');

pop = double(population_data.pop);
inf_raw = double(raw_data.inf_temp);
hos_raw = double(raw_data.hos_temp);

if isfield(raw_data,'scenario_index')
    assert(double(raw_data.scenario_index) == 12762, ...
        'The selected raw file is not Scenario 12762.');
end

% Expected dimensions:
% age x ensemble x (3 risks + aggregate) x week x compartment set
num_age = size(inf_raw,1);
num_ens = size(inf_raw,2);
num_risk = 3;

assert(num_age == 11,'Expected 11 age groups.');
assert(size(inf_raw,3) >= 4, ...
    'Expected three risk groups plus an aggregate risk group.');
assert(size(inf_raw,5) == 2, ...
    'Expected two compartment sets.');
assert(isequal(size(inf_raw),size(hos_raw)), ...
    'inf_temp and hos_temp have different dimensions.');
assert(isequal(size(pop),[11 3]), ...
    'Expected pop to be an 11 x 3 matrix.');

%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
% COLOURS AND LABELS
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%

% Light colours: total across both compartment sets.
light_colours = zeros(3,3);
light_colours(1,:) = rgb('Orchid');
light_colours(2,:) = rgb('Orange');
light_colours(3,:) = rgb('LightSkyBlue');

% Dark colours: compartment set 2 only.
dark_colours = zeros(3,3);
dark_colours(1,:) = rgb('MediumOrchid');
dark_colours(2,:) = rgb('DarkOrange');
dark_colours(3,:) = rgb('DeepSkyBlue');

age_labels_11 = { ...
    '[0-5)','[5,10)','[10,20)','[20,30)','[30,40)', ...
    '[40-50)','[50,60)','[60,70)','[70,80)','[80,90)','90+'};

age_labels_7 = { ...
    '[0-40)','[40-50)','[50,60)','[60,70)', ...
    '[70,80)','[80,90)','90+'};

%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
% AGGREGATE RAW OUTCOMES
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%

% Risk entry 4 is already the aggregate of entries 1:3.
% Use only high, medium and low risk to avoid double counting.
inf_by_risk = inf_raw(:,:,1:num_risk,:,:);
hos_by_risk = hos_raw(:,:,1:num_risk,:,:);

% Cumulative totals over 24 weeks and both compartment sets.
% Dimensions after squeeze: age x ensemble x risk.
inf_total = squeeze(sum(sum(inf_by_risk,5),4));
hos_total = squeeze(sum(sum(hos_by_risk,5),4));

% Cumulative outcomes in compartment set 2 only.
inf_set2 = squeeze(sum(inf_by_risk(:,:,:,:,2),4));
hos_set2 = squeeze(sum(hos_by_risk(:,:,:,:,2),4));

%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
% PANEL A DATA: INFECTIONS / AGE-RISK POPULATION
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%

inf_total_fraction = zeros(num_age,num_ens,num_risk);
inf_set2_fraction = zeros(num_age,num_ens,num_risk);

for r = 1:num_risk
    inf_total_fraction(:,:,r) = bsxfun(@rdivide, ...
        inf_total(:,:,r),pop(:,r));
    inf_set2_fraction(:,:,r) = bsxfun(@rdivide, ...
        inf_set2(:,:,r),pop(:,r));
end

% Posterior means: age x risk.
inf_total_mean = squeeze(mean(inf_total_fraction,2));
inf_set2_mean = squeeze(mean(inf_set2_fraction,2));

% Flatten as high, medium, low within each age group.
inf_total_plot = reshape(inf_total_mean.',[],1);
inf_set2_plot = reshape(inf_set2_mean.',[],1);

%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
% FIGURE 1
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%

xbar = (1:num_age*num_risk)';
total_bar_colours = repmat(light_colours,num_age,1);
set2_bar_colours = repmat(dark_colours,num_age,1);

fig1 = figure(1);
set(fig1,'Color','w','Units','Normalized', ...
    'OuterPosition',[0 0 1 1]);

axes1 = axes(fig1);
hold(axes1,'on');

bar_total = bar(axes1,xbar,inf_total_plot);
bar_total.FaceColor = 'flat';
bar_total.CData = total_bar_colours;

bar_set2 = bar(axes1,xbar,inf_set2_plot);
bar_set2.FaceColor = 'flat';
bar_set2.CData = set2_bar_colours;

legend_colours = [ ...
    dark_colours(1,:); light_colours(1,:); ...
    dark_colours(2,:); light_colours(2,:); ...
    dark_colours(3,:); light_colours(3,:)];

legend_handles = gobjects(6,1);
for i = 1:6
    legend_handles(i) = plot(axes1,nan,nan,'s', ...
        'MarkerFaceColor',legend_colours(i,:), ...
        'MarkerEdgeColor','none','MarkerSize',10);
end

legend_labels_inf = { ...
    'Compartment set 2 - high risk', ...
    'Total infections - high risk', ...
    'Compartment set 2 - medium risk', ...
    'Total infections - medium risk', ...
    'Compartment set 2 - low risk', ...
    'Total infections - low risk'};

legend1 = legend(axes1,legend_handles,legend_labels_inf, ...
    'Location','northeast','FontSize',20, ...
    'FontWeight','normal');
legend1.AutoUpdate = 'off';

if isprop(legend1,'ItemTokenSize')
    legend1.ItemTokenSize = [14 9];
end

ylabel(axes1,'Inf. to pop. ratio in each age-risk group', ...
    'FontSize',30);

xticks(axes1,xbar(2:3:end));
xticklabels(axes1,age_labels_11);
xtickangle(axes1,0);

set(axes1,'FontSize',30,'FontWeight','normal', ...
    'Box','on','TickDir','in');

annotation(fig1,'textbox', ...
    [0.13 0.94 0.75 0.045], ...
    'String','A: Total infections as fraction of age-risk group population', ...
    'LineStyle','none','FontSize',40, ...
    'FontWeight','normal','FitBoxToText','off');

hold(axes1,'off');

%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
% PANEL B DATA: 1000 x HOSPITALIZATIONS / AGE-RISK POPULATION
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%

% Aggregate the first five age categories into [0-40).
age_blocks = {1:5,6,7,8,9,10,11};
num_hosp_age = numel(age_blocks);

hosp_total_mean = zeros(num_hosp_age,num_risk);
hosp_set2_mean = zeros(num_hosp_age,num_risk);

for a = 1:num_hosp_age
    age_index = age_blocks{a};

    for r = 1:num_risk
        group_population = sum(pop(age_index,r));

        total_counts = reshape( ...
            sum(hos_total(age_index,:,r),1),1,num_ens);
        set2_counts = reshape( ...
            sum(hos_set2(age_index,:,r),1),1,num_ens);

        hosp_total_mean(a,r) = mean( ...
            1000*total_counts/group_population);
        hosp_set2_mean(a,r) = mean( ...
            1000*set2_counts/group_population);
    end
end

hosp_total_plot = reshape(hosp_total_mean.',[],1);
hosp_set2_plot = reshape(hosp_set2_mean.',[],1);

%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
% FIGURE 2
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%

xbar = (1:num_hosp_age*num_risk)';
total_bar_colours = repmat(light_colours,num_hosp_age,1);
set2_bar_colours = repmat(dark_colours,num_hosp_age,1);

fig2 = figure(2);
set(fig2,'Color','w','Units','Normalized', ...
    'OuterPosition',[0 0 1 1]);

axes2 = axes(fig2);
hold(axes2,'on');

bar_total = bar(axes2,xbar,hosp_total_plot);
bar_total.FaceColor = 'flat';
bar_total.CData = total_bar_colours;

bar_set2 = bar(axes2,xbar,hosp_set2_plot);
bar_set2.FaceColor = 'flat';
bar_set2.CData = set2_bar_colours;

legend_handles = gobjects(6,1);
for i = 1:6
    legend_handles(i) = plot(axes2,nan,nan,'s', ...
        'MarkerFaceColor',legend_colours(i,:), ...
        'MarkerEdgeColor','none','MarkerSize',10);
end

legend_labels_hos = { ...
    'Compartment set 2 - high risk', ...
    'Total hospitalizations - high risk', ...
    'Compartment set 2 - medium risk', ...
    'Total hospitalizations - medium risk', ...
    'Compartment set 2 - low risk', ...
    'Total hospitalizations - low risk'};

legend2 = legend(axes2,legend_handles,legend_labels_hos, ...
    'Location','northwest','FontSize',20, ...
    'FontWeight','normal');
legend2.AutoUpdate = 'off';

if isprop(legend2,'ItemTokenSize')
    legend2.ItemTokenSize = [14 9];
end

ylabel(axes2,'Hosp. to inf. ratio in each age-risk group', ...
    'FontSize',34);

xticks(axes2,xbar(2:3:end));
xticklabels(axes2,age_labels_7);
xtickangle(axes2,0);

set(axes2,'FontSize',30,'FontWeight','normal', ...
    'Box','on','TickDir','in');

annotation(fig2,'textbox', ...
    [0.13 0.94 0.75 0.045], ...
    'String','B: Total hosp. as fraction of inf. in each age-risk group', ...
    'LineStyle','none','FontSize',40, ...
    'FontWeight','normal','FitBoxToText','off');

hold(axes2,'off');

