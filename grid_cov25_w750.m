%% scenarios_optim3_fixed25_fine1pct_waning_range750.m
%
% Fixed-total-coverage optimization, cluster-ready version.
% The seven coarse-grid cells other than age 20-49 H+M retain their original
% values. For each combination, age 20-49 H+M coverage is calculated so that
% exactly TARGET_TOTAL_COVERAGE of the full population is vaccinated.
% Invalid allocations and allocations violating the original ordering rules
% are removed before simulation. The primary objective is to minimize mean
% cumulative hospitalizations across the ensemble.
%
% Configuration:
%   target total coverage = 25%; waning enabled; initial range = 750.

close all
clearvars
clc

t_start = tic;
rng(2,'twister');

%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
% USER SETTINGS
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%

TARGET_TOTAL_COVERAGE = 0.25;
WANING_ENABLED = true;
INITIAL_RANGE = 750;

RUN_TAG = 'fixed25_fine1pct_waning_range750';

% If true and the output MAT-file already exists, continue from the last
% completely written scenario.
RESUME = true;

% Number of scenarios buffered in RAM before writing summaries to disk.
% Larger values reduce filesystem I/O. 500 is deliberately conservative.
WRITE_CHUNK_SIZE = 500;

% Save complete raw hos/inf outputs for these scenario indices.
% Scenario 1 = no vaccination
% Scenario 2 = observed 2023-2024 vaccination (v_real)
% Grid scenarios start at scenario 3.
SAVE_RAW_SCENARIOS = [1 2];

%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
% LOCATE PROJECT AND ADD PATHS
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%

script_fullpath = mfilename('fullpath');
script_dir      = fileparts(script_fullpath);
project_root = script_dir;

cd(project_root);
addpath(genpath(project_root));

output_dir = fullfile(project_root,'Output');

if ~exist(output_dir,'dir')
    mkdir(output_dir);
end

output_file = fullfile(output_dir, ...
    ['scenarios_optim3_' RUN_TAG '_results.mat']);

raw_output_dir = fullfile(output_dir, ...
    ['scenarios_optim3_' RUN_TAG '_raw']);

if ~exist(raw_output_dir,'dir')
    mkdir(raw_output_dir);
end

fprintf('\nProject root : %s\n',project_root);
fprintf('Output file  : %s\n\n',output_file);

%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
% LOAD DATA AND PARAMETER ESTIMATES
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
load(fullfile(project_root,'Data','x_e.mat'),'x_e');
load(fullfile(project_root,'Data','pop.mat'),'pop');
load(fullfile(project_root,'Data','cont.mat'),'cont');

% load Output/x_e              % load parameter estimates
% 
% load Data/pop                % load population 
% load Data/cont;              % load contact survey rounds

%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
% MODEL INITIALIZATION
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%

num_risk  = 3;      % high, medium, low
num_times = 24;     % number of weeks
num_cat   = 11;     % number of age categories
num_out   = 18;     % number of SEIRHS state outputs
num_ens   = 300;    % ensemble members
num_vax   = 2;      % compartment sets
num_para  = 22;

para = x_e(end-num_para+1:end,:,end);

% Preserve the estimated waning parameter for the first configuration.
% Set WANING_ENABLED=false in later runs to reproduce the no-waning case.
if ~WANING_ENABLED
    para(end,:) = zeros(1,num_ens);
end

% Contact matrix
contacts = squeeze(cont(end-1,:,:,:,:));

% Initial population
pop0 = pop;

%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
% CALIBRATIONS
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%

range = INITIAL_RANGE;
para(end-num_para+1,:) = range*ones(1,num_ens);

deltac = [1/8; 1/3; 1/3];

delta = repmat( ...
    [ones(2,1)*deltac(2); ...
     deltac(3); ...
     ones(8,1)*deltac(1)], ...
    1,num_ens);

delta = repmat(permute(delta,[3 2 1]),num_risk,1,1,2);

VX = zeros(1,num_risk,num_cat);

%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
% VACCINE EFFECTIVENESS / PROTECTION
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%

% First compartment set
p1_inf = 0.36*ones(num_cat,num_risk);

% Second compartment set
p2_inf = 0.74*ones(num_cat,num_risk);

% Unconditional protection against hospitalization in first set
p1_unc_hos = 0.835*ones(num_cat,num_risk);

% Conditional protection against hospitalization given infection
p1_hos = min(max( ...
    (p1_unc_hos-p1_inf)./(1-p1_inf), ...
    0),1);

% Age/risk-specific additional protection for the second compartment set
p2n = [ ...
    0.63*ones(7,num_risk); ...
    ones(2,1)*[0.73 0.67 0.67]; ...
    ones(2,1)*[0.64 0.64 0.69] ...
    ];

p2_unc_hos = 1-(1-p2n).*(1-p1_unc_hos);

p2_hos = min(max( ...
    (p2_unc_hos-p2_inf)./(1-p2_inf), ...
    0),1);

%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
% OBSERVED VACCINATION SCENARIO (2023-2024)
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%

v_real = [ ...
    0       0       0;
    0       0       0;
    0       0       0;
    0.06    0.03    0.01;
    0.06    0.03    0.01;
    0.06    0.03    0.01;
    0.15    0.09    0.05;
    0.46    0.39    0.36;
    0.65    0.61    0.60;
    0.68    0.62    0.63;
    0.68    0.62    0.63];

%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
% GENERATE FIXED-TOTAL-COVERAGE VACCINATION GRID
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
%
% Grid columns:
%   1  age 20-49, high+medium risk (calculated, not gridded)
%   2  age 20-49, low risk
%   3  age 50-59, high+medium risk
%   4  age 50-59, low risk
%   5  age 60-69, high+medium risk
%   6  age 60-69, low risk
%   7  age 70+,   high+medium risk
%   8  age 70+,   low risk
%

% Coverage ranges for the 25% fixed-total-coverage analysis, evaluated at
% a one-percentage-point resolution.
s20_L  = 0:1:18;
s50_HM = 13:1:28;
s50_L  = 13:1:28;
s60_HM = 33:1:53;
s60_L  = 33:1:53;
s70_HM = 53:1:73;
s70_L  = 53:1:73;

% Validate the population matrix before using population weights.
pop_for_grid = double(squeeze(pop0));
if isequal(size(pop_for_grid),[3 11])
    pop_for_grid = pop_for_grid';
end
assert(isequal(size(pop_for_grid),[11 3]), ...
    'pop0 must reduce to an 11 x 3 age-by-risk matrix.');
assert(all(isfinite(pop_for_grid(:))) && all(pop_for_grid(:) >= 0), ...
    'pop0 contains invalid population values.');

population_total = sum(pop_for_grid,'all');
population_20_49_HM = sum(pop_for_grid(4:6,1:2),'all');
assert(population_total > 0 && population_20_49_HM > 0, ...
    'Population totals required for the fixed-coverage calculation are zero.');

% Population counts corresponding to the seven gridded cells.
population_other_cells = [ ...
    sum(pop_for_grid(4:6,3),'all'), ...
    sum(pop_for_grid(7,1:2),'all'), ...
    pop_for_grid(7,3), ...
    sum(pop_for_grid(8,1:2),'all'), ...
    pop_for_grid(8,3), ...
    sum(pop_for_grid(9:11,1:2),'all'), ...
    sum(pop_for_grid(9:11,3),'all')];

target_vaccinated_people = TARGET_TOTAL_COVERAGE * population_total;
tol_pct = 1e-9;

% A full ndgrid at one-percentage-point resolution would contain almost
% 299 million rows. Construct only rows that
% already satisfy the fixed within-age and cross-age ordering constraints.
num_raw_combinations = ...
    numel(s20_L) * numel(s50_HM) * numel(s50_L) * ...
    numel(s60_HM) * numel(s60_L) * ...
    numel(s70_HM) * numel(s70_L);

% The retained grid is grown in blocks if the initial allocation is not
% sufficient. Columns follow the seven-cell order documented above.
allocation_capacity = 100000;
grid7_pct = zeros(allocation_capacity,7);
coverage_20_49_HM_pct = zeros(allocation_capacity,1);

num_ordered_candidates = 0;
num_retained = 0;

for value70L = s70_L

    % At age 70+, H+M coverage must be at least as high as L coverage;
    % equality is allowed.
    valid70HM = s70_HM(s70_HM >= value70L);

    for value70HM = valid70HM

        % Cross-age chain: 70L >= 60HM.
        valid60HM = s60_HM(s60_HM <= value70L);

        for value60HM = valid60HM

           % At age 60-69, H+M coverage must be at least as high as L coverage;
            % equality is allowed.
            valid60L = s60_L(s60_L <= value60HM);

            for value60L = valid60L

                % Cross-age chain: 60L >= 50HM.
                valid50HM = s50_HM(s50_HM <= value60L);

                % Build all admissible 50-59 and 20-49 low-risk choices
                % for this older-age allocation in one small vectorized
                % batch. This avoids millions of scalar loop iterations.
                [candidate50HM,candidate50L,candidate20L] = ndgrid( ...
                    valid50HM,s50_L,s20_L);

                candidate50HM = candidate50HM(:);
                candidate50L = candidate50L(:);
                candidate20L = candidate20L(:);

                % At age 50-59, equality is allowed.
                valid50_pair = candidate50L <= candidate50HM;

                candidate50HM = candidate50HM(valid50_pair);
                candidate50L = candidate50L(valid50_pair);
                candidate20L = candidate20L(valid50_pair);

                n_batch = numel(candidate20L);
                num_ordered_candidates = ...
                    num_ordered_candidates + n_batch;

                candidate_grid7 = [ ...
                    candidate20L, ...
                    candidate50HM,candidate50L, ...
                    repmat([ ...
                        value60HM,value60L, ...
                        value70HM,value70L],n_batch,1)];

                vaccinated_other_candidate = sum( ...
                    (candidate_grid7/100) .* ...
                    population_other_cells,2);

                candidate20HM = 100 * ...
                    (target_vaccinated_people - ...
                     vaccinated_other_candidate) / ...
                    population_20_49_HM;

                % Residual coverage must be a valid percentage.
                is_valid = ...
                    isfinite(candidate20HM) & ...
                    candidate20HM >= -tol_pct & ...
                    candidate20HM <= 100+tol_pct;

                % Within age 20-49: H+M >= L.
                is_valid = is_valid & ...
                    candidate20HM >= candidate20L-tol_pct;

                % Final link in the descending chain:
                % 50L >= 20-49 H+M.
                is_valid = is_valid & ...
                    candidate50L >= candidate20HM-tol_pct;

                candidate_grid7 = candidate_grid7(is_valid,:);
                candidate20HM = candidate20HM(is_valid);
                n_new = size(candidate_grid7,1);

                if n_new == 0
                    continue
                end

                first_new = num_retained + 1;
                num_retained = num_retained + n_new;

                % Double the arrays until they can hold this batch.
                while num_retained > size(grid7_pct,1)
                    new_capacity = 2*size(grid7_pct,1);
                    grid7_pct(new_capacity,7) = 0;
                    coverage_20_49_HM_pct(new_capacity,1) = 0;
                end

                new_rows = first_new:num_retained;
                grid7_pct(new_rows,:) = candidate_grid7;
                coverage_20_49_HM_pct(new_rows) = candidate20HM;
            end
        end
    end
end

% Remove unused preallocated rows.
grid7_pct = grid7_pct(1:num_retained,:);
coverage_20_49_HM_pct = ...
    coverage_20_49_HM_pct(1:num_retained);

assert(num_retained > 0, ...
    'No valid strategies remain for the requested total coverage.');

% Clamp only negligible floating-point excursions at the boundaries.
coverage_20_49_HM_pct = min(max(coverage_20_49_HM_pct,0),100);

% Final column order is compatible with the earlier scripts.
prod3_pct = single([ ...
    coverage_20_49_HM_pct, ...
    grid7_pct(:,1), ...
    grid7_pct(:,2:7)]);

num_grid_scen = size(prod3_pct,1);
assert(num_grid_scen > 0, ...
    'No valid strategies remain for the requested total coverage.');

% Verify population-weighted total coverage for every retained strategy.
vaccinated_check = ...
    (double(prod3_pct(:,1))/100)*population_20_49_HM + ...
    sum((double(prod3_pct(:,2:8))/100) .* population_other_cells,2);

coverage_check = vaccinated_check/population_total;
max_coverage_error = max(abs(coverage_check-TARGET_TOTAL_COVERAGE));

assert(max_coverage_error < 1e-7, ...
    'At least one strategy does not attain the target total coverage.');

fprintf('\nRaw seven-cell combinations: %s\n', ...
    char(string(num_raw_combinations)));
fprintf('Candidates satisfying explicit ordering before residual checks: %s\n', ...
    char(string(num_ordered_candidates)));
fprintf('Valid fixed-coverage grid scenarios: %s\n', ...
    char(string(num_grid_scen)));
fprintf('Calculated age 20-49 H+M coverage: %.6f%% to %.6f%%\n', ...
    min(prod3_pct(:,1)),max(prod3_pct(:,1)));
fprintf('Maximum total-coverage error: %.3g\n',max_coverage_error);

num_scen = num_grid_scen + 2;

fprintf('Total scenarios including 2 baselines: %s\n\n', ...
    char(string(num_scen)));

clear grid7_pct vaccinated_check coverage_check
clear coverage_20_49_HM_pct pop_for_grid
clear candidate_grid7 vaccinated_other_candidate candidate20HM is_valid
clear candidate20L candidate50HM candidate50L valid50_pair
clear n_batch n_new first_new new_rows
clear valid70HM valid60HM valid60L valid50HM

%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
% OUTPUT FILE INITIALIZATION / RESUME
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%

new_output = ~isfile(output_file);

if ~new_output && ~RESUME
    fprintf('RESUME=false: deleting existing output file.\n');
    delete(output_file);
    new_output = true;
end

if new_output

    fprintf('Creating new MAT-file...\n');

    M = matfile(output_file,'Writable',true);

    % Dimensions / model configuration
    M.num_risk      = num_risk;
    M.num_times     = num_times;
    M.num_cat       = num_cat;
    M.num_out       = num_out;
    M.num_ens       = num_ens;
    M.num_vax       = num_vax;
    M.num_para      = num_para;
    M.num_grid_scen = num_grid_scen;
    M.num_scen      = num_scen;

    % Model parameters needed for reproducibility
    M.range      = range;
    M.deltac     = deltac;
    M.para       = para;
    M.delta      = delta;
    M.VX         = VX;
    M.contacts   = contacts;
    M.pop0       = pop0;

    M.p1_inf     = p1_inf;
    M.p2_inf     = p2_inf;
    M.p1_unc_hos = p1_unc_hos;
    M.p1_hos     = p1_hos;
    M.p2n        = p2n;
    M.p2_unc_hos = p2_unc_hos;
    M.p2_hos     = p2_hos;

    M.v_real = v_real;

    % Fixed-coverage grid definition and retained valid strategies.
    M.target_total_coverage = TARGET_TOTAL_COVERAGE;
    M.waning_enabled = WANING_ENABLED;
    M.initial_range = INITIAL_RANGE;
    M.num_raw_combinations = num_raw_combinations;
    M.num_ordered_candidates = num_ordered_candidates;
    M.population_total = population_total;
    M.population_20_49_HM = population_20_49_HM;
    M.population_other_cells = population_other_cells;
    M.max_coverage_error = max_coverage_error;

    M.s20_L  = s20_L;
    M.s50_HM = s50_HM;
    M.s50_L  = s50_L;
    M.s60_HM = s60_HM;
    M.s60_L  = s60_L;
    M.s70_HM = s70_HM;
    M.s70_L  = s70_L;

    % Single precision preserves the calculated decimal percentages while
    % keeping the stored grid compact.
    M.prod3_pct = prod3_pct;

    M.grid_column_labels = { ...
        'age20_49_HM', ...
        'age20_49_L', ...
        'age50_59_HM', ...
        'age50_59_L', ...
        'age60_69_HM', ...
        'age60_69_L', ...
        'age70plus_HM', ...
        'age70plus_L'};

    M.baseline_labels = { ...
        'no_vaccination', ...
        'observed_vaccination_2023_2024'};

    % Summary columns for hos_summary and inf_summary.
    % All summaries are calculated across the 300 ensemble members after
    % summing counts over:
    %   age categories,
    %   the three actual risk groups (1:num_risk),
    %   all modeled weeks,
    %   both vaccination compartment sets.
    %
    % Dimension num_risk+1 in project_burden2 is NOT added again here,
    % preventing possible double counting of an aggregate risk category.
    M.summary_column_labels = { ...
        'mean', ...
        'median', ...
        'sd', ...
        'p2_5', ...
        'p25', ...
        'p75', ...
        'p97_5'};

    % Preallocate compact summaries directly on disk.
    % single precision is more than sufficient for these stored summaries.
    M.hos_summary(num_scen,7) = single(0);
    M.inf_summary(num_scen,7) = single(0);

    % Checkpoint / status information.
    M.last_completed_scenario = 0;
    M.run_completed           = false;
    M.failed_scenario         = 0;
    M.last_error              = '';
    M.random_seed             = 2;
    M.run_tag                 = RUN_TAG;
    M.created_on              = char(datetime('now','Format','yyyy-MM-dd HH:mm:ss'));

    % Save the SLURM job identifier when available.
    slurm_job_id = getenv('SLURM_JOB_ID');
    if isempty(slurm_job_id)
        slurm_job_id = 'local';
    end
    M.last_slurm_job_id = slurm_job_id;

    % Save the source code itself for reproducibility.
    try
        M.script_source = fileread([script_fullpath '.m']);
    catch
        M.script_source = 'Source code could not be embedded.';
    end

    last_completed = 0;

else

    fprintf('Existing MAT-file found. Checking compatibility...\n');

    M = matfile(output_file,'Writable',true);

    % Basic protection against accidentally resuming an incompatible run.
    if M.num_scen ~= num_scen
        error(['Existing output file contains %d scenarios, but the current ' ...
               'script generates %d. Change RUN_TAG or remove the old file.'], ...
               M.num_scen,num_scen);
    end

    if M.target_total_coverage ~= TARGET_TOTAL_COVERAGE || ...
       M.waning_enabled ~= WANING_ENABLED || ...
       M.initial_range ~= INITIAL_RANGE || ...
       ~isequaln(M.prod3_pct,prod3_pct)
        error(['The existing output file uses a different fixed-coverage ' ...
               'configuration or grid. Change RUN_TAG or remove the old file.']);
    end

    if ~isequaln(M.para,para) || ...
       ~isequaln(M.p1_inf,p1_inf) || ...
       ~isequaln(M.p2_inf,p2_inf) || ...
       ~isequaln(M.p1_hos,p1_hos) || ...
       ~isequaln(M.p2_hos,p2_hos)
        error(['The existing output file was generated with different model ' ...
               'parameters. Change RUN_TAG or remove the old output file.']);
    end

    last_completed = double(M.last_completed_scenario);

    slurm_job_id = getenv('SLURM_JOB_ID');
    if isempty(slurm_job_id)
        slurm_job_id = 'local';
    end
    M.last_slurm_job_id = slurm_job_id;

    fprintf('Resume enabled.\n');
    fprintf('Last completed scenario: %s / %s\n', ...
        char(string(last_completed)),char(string(num_scen)));

end

%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
% ENSURE REQUESTED RAW SCENARIOS EXIST
% AND SAVE BASELINE SUMMARIES
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%

% Always include baseline scenarios 1 and 2
SAVE_RAW_SCENARIOS = unique([1 2 SAVE_RAW_SCENARIOS(:)']);

SAVE_RAW_SCENARIOS = SAVE_RAW_SCENARIOS( ...
    SAVE_RAW_SCENARIOS >= 1 & SAVE_RAW_SCENARIOS <= num_scen);

for raw_idx = SAVE_RAW_SCENARIOS

    raw_file = fullfile(raw_output_dir, ...
        sprintf('scenario_%09d_raw.mat',raw_idx));

    %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
    % IF RAW FILE DOES NOT EXIST: RUN MODEL AND SAVE IT
    %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%

    if ~isfile(raw_file)

        fprintf('\nRunning requested raw scenario %d...\n',raw_idx);

        v_frac_current = get_vfrac_for_scenario( ...
            raw_idx,v_real,prod3_pct,num_cat,num_risk);

        [hos_temp,inf_temp] = project_burden2( ...
            contacts,pop0,num_ens,num_out,num_risk,num_cat, ...
            VX,delta,para,num_times, ...
            p1_inf,p1_hos,p2_inf,p2_hos,v_frac_current);

        scenario_index = raw_idx;

        if raw_idx == 1

            scenario_description = 'no_vaccination';
            grid_parameters_pct = [];

        elseif raw_idx == 2

            scenario_description = ...
                'observed_vaccination_2023_2024';
            grid_parameters_pct = [];

        else

            scenario_description = 'fixed_total_coverage_optimization';
            grid_parameters_pct = prod3_pct(raw_idx-2,:);

        end

        save(raw_file, ...
            'scenario_index', ...
            'scenario_description', ...
            'grid_parameters_pct', ...
            'v_frac_current', ...
            'hos_temp', ...
            'inf_temp', ...
            'num_risk', ...
            'num_times', ...
            'num_cat', ...
            'num_ens', ...
            'num_vax', ...
            'p1_inf', ...
            'p1_hos', ...
            'p2_inf', ...
            'p2_hos', ...
            '-v7.3');

        fprintf('Raw scenario saved: %s\n',raw_file);

    else

        %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
        % RAW FILE ALREADY EXISTS:
        % LOAD IT INSTEAD OF RUNNING project_burden2 AGAIN
        %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%

        fprintf('\nRaw scenario %d already exists. Loading it...\n',raw_idx);

        raw_data = load(raw_file,'hos_temp','inf_temp');

        hos_temp = raw_data.hos_temp;
        inf_temp = raw_data.inf_temp;

        clear raw_data

    end


    %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
    % SAVE SUMMARY FOR BASELINE SCENARIOS 1 AND 2
    %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%

    if raw_idx <= 2

        hos_stats = summarize_total_burden(hos_temp,num_risk);
        inf_stats = summarize_total_burden(inf_temp,num_risk);

        M.hos_summary(raw_idx,:) = hos_stats;
        M.inf_summary(raw_idx,:) = inf_stats;

        fprintf('Summary saved for baseline scenario %d.\n',raw_idx);

    end

    clear hos_temp inf_temp v_frac_current

end


%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
% BASELINE SCENARIOS 1 AND 2 ARE NOW COMPLETE
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%

if last_completed < 2

    M.last_completed_scenario = 2;
    last_completed = 2;

    fprintf('\nBaseline scenarios 1 and 2 completed and saved.\n');

end

%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
% MAIN SCENARIO LOOP WITH CHECKPOINTING
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%

start_scenario = last_completed + 1;

if start_scenario > num_scen

    fprintf('\nAll scenarios were already completed.\n');
    M.run_completed = true;

else

    fprintf('\nStarting main loop at scenario %s / %s\n', ...
        char(string(start_scenario)),char(string(num_scen)));

    % Buffers: summaries are written to the MAT-file in blocks rather than
    % one tiny filesystem write per scenario.
    hos_buffer = zeros(WRITE_CHUNK_SIZE,7,'single');
    inf_buffer = zeros(WRITE_CHUNK_SIZE,7,'single');

    buffer_count = 0;
    buffer_first_scenario = start_scenario;

    current_scenario = start_scenario;

    try

        for i = start_scenario:num_scen

            current_scenario = i;

            % Build only the 11 x 3 vaccination matrix needed now.
            v_frac_current = get_vfrac_for_scenario( ...
                i,v_real,prod3_pct,num_cat,num_risk);

            % Run model.
            [hos_temp,inf_temp] = project_burden2( ...
                contacts,pop0,num_ens,num_out,num_risk,num_cat, ...
                VX,delta,para,num_times, ...
                p1_inf,p1_hos,p2_inf,p2_hos,v_frac_current);

            % Compact summaries across ensemble members.
            hos_stats = summarize_total_burden(hos_temp,num_risk);
            inf_stats = summarize_total_burden(inf_temp,num_risk);

            buffer_count = buffer_count + 1;
            hos_buffer(buffer_count,:) = hos_stats;
            inf_buffer(buffer_count,:) = inf_stats;

            % Raw outputs for selected scenarios are normally created by
            % the pre-pass above, but keep this guard for completeness.
            if ismember(i,SAVE_RAW_SCENARIOS)

                raw_file = fullfile(raw_output_dir, ...
                    sprintf('scenario_%09d_raw.mat',i));

                if ~isfile(raw_file)

                    scenario_index = i;

                    if i == 1
                        scenario_description = 'no_vaccination';
                        grid_parameters_pct = [];
                    elseif i == 2
                        scenario_description = ...
                            'observed_vaccination_2023_2024';
                        grid_parameters_pct = [];
                    else
                        scenario_description = 'fixed_total_coverage_optimization';
                        grid_parameters_pct = prod3_pct(i-2,:); 
                    end

                    save(raw_file, ...
                        'scenario_index', ...
                        'scenario_description', ...
                        'grid_parameters_pct', ...
                        'v_frac_current', ...
                        'hos_temp', ...
                        'inf_temp', ...
                        '-v7.3');
                end
            end

            clear hos_temp inf_temp v_frac_current

            % Write a complete block to disk.
            if buffer_count == WRITE_CHUNK_SIZE

                block_last = i;
                block_first = buffer_first_scenario;

                M.hos_summary(block_first:block_last,:) = ...
                    hos_buffer(1:buffer_count,:);

                M.inf_summary(block_first:block_last,:) = ...
                    inf_buffer(1:buffer_count,:);

                % Update checkpoint only AFTER the block is safely written.
                M.last_completed_scenario = block_last;
                M.failed_scenario = 0;
                M.last_error = '';

                fprintf('Saved through scenario %s / %s\n', ...
                    char(string(block_last)),char(string(num_scen)));

                buffer_count = 0;
                buffer_first_scenario = i + 1;
            end
        end

        % Flush final partial buffer.
        if buffer_count > 0

            block_last = num_scen;
            block_first = buffer_first_scenario;

            M.hos_summary(block_first:block_last,:) = ...
                hos_buffer(1:buffer_count,:);

            M.inf_summary(block_first:block_last,:) = ...
                inf_buffer(1:buffer_count,:);

            M.last_completed_scenario = block_last;
        end

        M.run_completed = true;
        M.failed_scenario = 0;
        M.last_error = '';
        M.completed_on = char(datetime('now','Format','yyyy-MM-dd HH:mm:ss'));
        M.elapsed_seconds_last_job = toc(t_start);

        fprintf('\n============================================================\n');
        fprintf('ALL SCENARIOS COMPLETED\n');
        fprintf('Output saved in:\n%s\n',output_file);
        fprintf('============================================================\n');

    catch ME

        % Save all successfully completed scenarios still present in buffer.
        % The failing scenario itself has NOT been appended to the buffer.
        if buffer_count > 0

            successful_last = current_scenario - 1;

            if successful_last >= buffer_first_scenario

                n_success = successful_last - buffer_first_scenario + 1;

                M.hos_summary(buffer_first_scenario:successful_last,:) = ...
                    hos_buffer(1:n_success,:);

                M.inf_summary(buffer_first_scenario:successful_last,:) = ...
                    inf_buffer(1:n_success,:);

                M.last_completed_scenario = successful_last;
            end
        end

        M.run_completed = false;
        M.failed_scenario = current_scenario;
        M.last_error = getReport(ME,'extended','hyperlinks','off');
        M.elapsed_seconds_last_job = toc(t_start);

        fprintf(2,'\n============================================================\n');
        fprintf(2,'JOB FAILED AT SCENARIO %d\n',current_scenario);
        fprintf(2,'Last completed scenario saved: %d\n', ...
            double(M.last_completed_scenario));
        fprintf(2,'Error information has been saved in:\n%s\n',output_file);
        fprintf(2,'============================================================\n\n');

        rethrow(ME);
    end
end

%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
% PRIMARY OPTIMUM: MINIMUM MEAN CUMULATIVE HOSPITALIZATIONS
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%

if M.run_completed

    grid_hos_mean = double(M.hos_summary(3:num_scen,1));
    [optimal_mean_cumulative_hospitalizations,optimal_grid_index] = ...
        min(grid_hos_mean,[],'omitnan');

    assert(isfinite(optimal_mean_cumulative_hospitalizations), ...
        'No finite mean cumulative hospitalization result was found.');

    optimal_scenario_index = optimal_grid_index + 2;
    optimal_grid_parameters_pct = prod3_pct(optimal_grid_index,:);

    M.optimal_scenario_index = optimal_scenario_index;
    M.optimal_grid_index = optimal_grid_index;
    M.optimal_mean_cumulative_hospitalizations = ...
        optimal_mean_cumulative_hospitalizations;
    M.optimal_grid_parameters_pct = optimal_grid_parameters_pct;
    M.primary_objective = ...
        'minimum_mean_cumulative_hospitalizations';

    % Export a human-readable ranking of every valid allocation.
    ranking = array2table(double(prod3_pct), ...
        'VariableNames',{ ...
        'age20_49_HM_pct','age20_49_L_pct', ...
        'age50_59_HM_pct','age50_59_L_pct', ...
        'age60_69_HM_pct','age60_69_L_pct', ...
        'age70plus_HM_pct','age70plus_L_pct'});

    ranking = addvars(ranking,(3:num_scen)', ...
        repmat(TARGET_TOTAL_COVERAGE,num_grid_scen,1), ...
        'Before',1, ...
        'NewVariableNames',{'scenario_index','total_coverage'});

    summary_names = string(M.summary_column_labels);
    hos_all = double(M.hos_summary(3:num_scen,:));
    inf_all = double(M.inf_summary(3:num_scen,:));

    for j = 1:numel(summary_names)
        suffix = char(summary_names(j));
        ranking.(['hos_' suffix]) = hos_all(:,j);
        ranking.(['inf_' suffix]) = inf_all(:,j);
    end

    ranking = sortrows(ranking,'hos_mean','ascend');
    ranking_file = fullfile(output_dir, ...
        ['scenarios_optim3_' RUN_TAG '_ranking.csv']);
    writetable(ranking,ranking_file);
    M.ranking_file = ranking_file;

    fprintf('\nPrimary optimum\n');
    fprintf('  Scenario index: %d\n',optimal_scenario_index);
    fprintf('  Mean cumulative hospitalizations: %.6g\n', ...
        optimal_mean_cumulative_hospitalizations);
    fprintf('  Coverage [20-49 HM, 20-49 L, 50-59 HM, 50-59 L, ');
    fprintf('60-69 HM, 60-69 L, 70+ HM, 70+ L] (%%):\n');
    fprintf('  %s\n',mat2str(double(optimal_grid_parameters_pct),6));
    fprintf('  Full ranking: %s\n',ranking_file);
end

toc(t_start);

%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
% LOCAL FUNCTIONS
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%

function v_frac_current = get_vfrac_for_scenario( ...
    scenario_index,v_real,prod3_pct,num_cat,num_risk)
%GET_VFRAC_FOR_SCENARIO Create only the vaccination matrix needed now.
%
% Scenario 1: no vaccination.
% Scenario 2: observed 2023-2024 vaccination.
% Scenario >=3: optimization grid.

    if scenario_index == 1

        v_frac_current = zeros(num_cat,num_risk);
        return

    elseif scenario_index == 2

        v_frac_current = v_real;
        return
    end

    grid_index = scenario_index - 2;

    if grid_index < 1 || grid_index > size(prod3_pct,1)
        error('Scenario index %d is outside the valid grid.',scenario_index);
    end

    row = double(prod3_pct(grid_index,:))/100;

    v_frac_current = zeros(num_cat,num_risk);

    % age 20-49
    v_frac_current(4:6,1:2) = row(1);
    v_frac_current(4:6,3)   = row(2);

    % age 50-60
    v_frac_current(7,1:2) = row(3);
    v_frac_current(7,3)   = row(4);

    % age 60-70
    v_frac_current(8,1:2) = row(5);
    v_frac_current(8,3)   = row(6);

    % age 70+
    v_frac_current(9:11,1:2) = row(7);
    v_frac_current(9:11,3)   = row(8);
end


function stats = summarize_total_burden(X,num_risk)
%SUMMARIZE_TOTAL_BURDEN Compact ensemble-level burden summaries.
%
% X dimensions are expected to be:
%   age x ensemble x (risk+aggregate) x time x vaccination-set
%
% We explicitly sum only risk groups 1:num_risk, not the possible
% aggregate (num_risk+1) category, to avoid double counting.
%
% Output:
%   [mean median sd p2.5 p25 p75 p97.5]

    X_actual_risk = X(:,:,1:num_risk,:,:);

    total_by_ensemble = squeeze( ...
        sum(X_actual_risk,[1 3 4 5]));

    total_by_ensemble = double(total_by_ensemble(:));

    q = prctile(total_by_ensemble,[2.5 25 75 97.5]);

    stats = single([ ...
        mean(total_by_ensemble), ...
        median(total_by_ensemble), ...
        std(total_by_ensemble), ...
        q(1), ...
        q(2), ...
        q(3), ...
        q(4)]);
end
