function [runs, outputDir] = vaccination_table_common()
%VACCINATION_TABLE_COMMON Load the nine fixed-coverage result MAT files.
% Place this helper in the same folder as the three table-generation scripts.

coverage = [15 20 25];
settings = { ...
    'waning_range750',   true,  750; ...
    'nowaning_range750', false, 750; ...
    'waning_range2000',  true, 2000};

runs = struct('coverage',{},'setting',{},'waning',{},'initialRange',{}, ...
    'file',{},'baselineFile',{},'scenarioTable',{},'baseline',{});
n = 0;
for c = 1:numel(coverage)
    for s = 1:size(settings,1)
        cov = coverage(c);
        setting = settings{s,1};
        tag = sprintf('fixed%d_fine1pct_%s',cov,setting);
        filename = ['scenarios_optim3_' tag '_results.mat'];
        file = locateResultFile(projectRoot,filename);
        % Pair this run's selected vaccination scenarios with scenario 1
        % from the raw folder for the same coverage, zeta and waning setting.
        baselineFile = locateNoVaccinationRawFile( ...
            projectRoot,file,tag,setting,cov);
        reference = load(baselineFile,'scenario_index', ...
            'scenario_description','hos_temp','inf_temp','num_risk');
        assert(isfield(reference,'hos_temp') && isfield(reference,'inf_temp'), ...
            'No-vaccination file %s must contain hos_temp and inf_temp.', ...
            baselineFile);
        if isfield(reference,'scenario_index')
            assert(double(reference.scenario_index)==1, ...
                'Expected scenario 1 (no vaccination) in %s.',baselineFile);
        end
        if isfield(reference,'scenario_description')
            assert(strcmpi(string(reference.scenario_description),'no_vaccination'), ...
                'File %s is not labelled as the no-vaccination scenario.', ...
                baselineFile);
        end
        if isfield(reference,'num_risk')
            referenceNumRisk = double(reference.num_risk);
        else
            referenceNumRisk = 3;
        end
        baselineHosStats = summarizeRawBurden( ...
            reference.hos_temp,referenceNumRisk);
        baselineInfStats = summarizeRawBurden( ...
            reference.inf_temp,referenceNumRisk);
        R = load(file,'prod3_pct','hos_summary','inf_summary','pop0', ...
            'target_total_coverage','waning_enabled','initial_range');

        required = {'prod3_pct','hos_summary','inf_summary','pop0'};
        for k = 1:numel(required)
            assert(isfield(R,required{k}), ...
                'MAT file %s is missing variable %s.',file,required{k});
        end
        grid = double(R.prod3_pct);
        hos = double(R.hos_summary);
        inf = double(R.inf_summary);
        assert(size(grid,2)==8,'Expected 8 grid coverage columns in %s.',file);
        assert(size(hos,1)==size(grid,1)+2 && size(inf,1)==size(grid,1)+2, ...
            'Grid and summary dimensions do not match in %s.',file);

        pop = double(squeeze(R.pop0));
        if isequal(size(pop),[3 11])
            pop = pop';
        end
        assert(isequal(size(pop),[11 3]), ...
            'pop0 in %s must reduce to an 11-by-3 matrix.',file);
        populationTotal = sum(pop,'all');
        assert(populationTotal>0,'Population total is zero in %s.',file);

        n = n+1;
        T = array2table(grid,'VariableNames',{ ...
            'age20_49_HM_pct','age20_49_L_pct', ...
            'age50_59_HM_pct','age50_59_L_pct', ...
            'age60_69_HM_pct','age60_69_L_pct', ...
            'age70plus_HM_pct','age70plus_L_pct'});
        T.scenario_index = (3:size(grid,1)+2)';
        T = movevars(T,'scenario_index','Before',1);
        T.total_coverage = repmat(cov/100,height(T),1);

        % Summary columns: mean, median, SD, 2.5%, 25%, 75%, 97.5%.
        T.hos_mean = hos(3:end,1);
        T.hos_p2_5 = hos(3:end,4);
        T.hos_p97_5 = hos(3:end,7);
        T.inf_mean = inf(3:end,1);
        T.inf_p2_5 = inf(3:end,4);
        T.inf_p97_5 = inf(3:end,7);

        T.infections_fraction_mean = T.inf_mean/populationTotal;
        T.infections_fraction_p2_5 = T.inf_p2_5/populationTotal;
        T.infections_fraction_p97_5 = T.inf_p97_5/populationTotal;
        T.hospitalizations_per_population = T.hos_mean/populationTotal;
        T.hospitalizations_per_population_p2_5 = ...
            T.hos_p2_5/populationTotal;
        T.hospitalizations_per_population_p97_5 = ...
            T.hos_p97_5/populationTotal;

        baselineHos = baselineHosStats(1);
        averted = baselineHos-T.hos_mean;
        T.relative_hospitalization_reduction = averted/baselineHos;
        vaccinated = zeros(height(T),1);
        for r = 1:height(T)
            v = coverageMatrix(grid(r,:)/100);
            vaccinated(r) = sum(v.*pop,'all');
        end
        T.vaccines_per_hospitalization_averted = vaccinated./averted;
        T.vaccines_per_hospitalization_averted(averted<=0) = NaN

  B = table(cov,string(setting),logical(settings{s,2}), ...
            settings{s,3},baselineHos,baselineHosStats(4),baselineHosStats(7), ...
            baselineHos/populationTotal, ...
            baselineHosStats(4)/populationTotal, ...
            baselineHosStats(7)/populationTotal, ...
            baselineInfStats(1)/populationTotal, ...
            baselineInfStats(4)/populationTotal, ...
            baselineInfStats(7)/populationTotal, ...
            'VariableNames',{'coverage_level','setting','waning', ...
            'initial_range','no_vax_hos_mean','no_vax_hos_p2_5', ...
            'no_vax_hos_p97_5','no_vax_hos_per_population_mean', ...
            'no_vax_hos_per_population_p2_5', ...
            'no_vax_hos_per_population_p97_5', ...
            'no_vax_infections_fraction_mean', ...
            'no_vax_infections_fraction_p2_5', ...
            'no_vax_infections_fraction_p97_5'});

        runs(n).coverage = cov;
        runs(n).setting = setting;
        runs(n).waning = logical(settings{s,2});
        runs(n).initialRange = settings{s,3};
        runs(n).file = file;
        runs(n).baselineFile = baselineFile;
        runs(n).scenarioTable = T;
        runs(n).baseline = B;
    end
end
end

function rawFile = locateNoVaccinationRawFile(projectRoot,resultFile,tag,setting,coverage)
% Locate scenario 1 in its separate raw-output file, never in the grid rows.
rawDirName = ['scenarios_optim3_' tag '_raw'];
[resultDir,~,~] = fileparts(resultFile);

% First check the run-specific raw folder used by the scenario scripts.
rawFile = fullfile(resultDir,rawDirName,'scenario_000000001_raw.mat');
if isfile(rawFile)
    return
end

% Raw baselines may be stored in a separate output tree. Match both the
% epidemiological setting and the coverage-specific run tag.
matches = dir(fullfile(projectRoot,'**','scenario_000000001_raw.mat'));
matches = matches(~[matches.isdir]);
keep = false(size(matches));
for j = 1:numel(matches)
    folderLower = lower(matches(j).folder);
    hasRunTag = contains(folderLower,lower(tag));
    hasLegacyCoverage = contains(folderLower,sprintf('%d%%',coverage)) || ...
        contains(regexprep(folderLower,'[^a-zA-Z0-9]',''), ...
                 sprintf('fixed%d',coverage));
    keep(j) = folderMatchesSetting(matches(j).folder,setting) && ...
        (hasRunTag || hasLegacyCoverage);
end
matches = matches(keep);
if numel(matches)==1
    rawFile = fullfile(matches(1).folder,matches(1).name);
    return
elseif numel(matches)>1
    error(['Found multiple no-vaccination raw files for %s at %d%% coverage. ' ...
        'Select or copy the intended one into %s.'],setting,coverage, ...
        fullfile(resultDir,rawDirName));
end

% Also support a layout where each run has its own folder and the raw file
% sits beside the corresponding results MAT file.
rawFile = fullfile(resultDir,'scenario_000000001_raw.mat');
if isfile(rawFile)
    return
end

% If the raw outputs are outside the project tree, ask for the matching file.
[fileName,folder] = uigetfile({'scenario_000000001_raw*.mat', ...
    'No-vaccination raw MAT file (scenario 1)'}, ...
    sprintf('Select scenario 1 for %d%%, %s',coverage,setting),projectRoot);
assert(~isequal(fileName,0), ...
    ['No no-vaccination raw file was found for %d%%, %s and file selection ' ...
     'was cancelled. Select its matching scenario_000000001_raw.mat.'], ...
    coverage,setting);
rawFile = fullfile(folder,fileName);
end

function tf = folderMatchesSetting(folder,setting)
% Accept both current RUN_TAG folders and the older wan_750/nowan_750 names.
p = lower(regexprep(folder,'[^a-zA-Z0-9]',''));
switch setting
    case 'waning_range750'
        tf = contains(p,'wan') && contains(p,'750') && ~contains(p,'nowan');
    case 'nowaning_range750'
        tf = (contains(p,'nowan') || contains(p,'nowaning')) && contains(p,'750');
    case 'waning_range2000'
        tf = contains(p,'wan') && contains(p,'2000') && ~contains(p,'nowan');
    otherwise
        tf = false;
end
end

function stats = summarizeRawBurden(X,numRisk)
% Return [mean median SD p2.5 p25 p75 p97.5] of cumulative ensemble burden.
X = double(X(:,:,1:numRisk,:,:));
totalByEnsemble = squeeze(sum(X,[1 3 4 5]));
totalByEnsemble = totalByEnsemble(:);
q = prctile(totalByEnsemble,[2.5 25 75 97.5]);
stats = [mean(totalByEnsemble),median(totalByEnsemble), ...
    std(totalByEnsemble),q(1),q(2),q(3),q(4)];
end

function file = locateResultFile(projectRoot,filename)
% Search recursively so results may be organized in coverage/scenario folders.
matches = dir(fullfile(projectRoot,'**',filename));
matches = matches(~[matches.isdir]);
assert(~isempty(matches), ...
    ['Could not find %s anywhere under %s. Check the filename and confirm ' ...
     'that the completed results MAT files are present.'],filename,projectRoot);
assert(numel(matches)==1, ...
    ['Found more than one file named %s under %s. Keep only the intended ' ...
     'copy in the project tree, or edit locateResultFile to choose a folder.'], ...
    filename,projectRoot);
file = fullfile(matches.folder,matches.name);
end

function v = coverageMatrix(row)
% Expand the eight age-risk percentages into the model's 11-by-3 layout.
v = zeros(11,3);
v(4:6,1:2) = row(1); v(4:6,3) = row(2);
v(7,1:2) = row(3);   v(7,3) = row(4);
v(8,1:2) = row(5);   v(8,3) = row(6);
v(9:11,1:2) = row(7); v(9:11,3) = row(8);
end