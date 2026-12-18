%% rivm_seasonal_hospitalizations.m
% Download the two RIVM weekly hospital/ICU admission files per age group,
% merge them, and compute cumulative admissions per season
% (1 September up to and including the last day of February).
%
% Source: https://data.rivm.nl/covid-19/
%   COVID-19_ziekenhuis_ic_opnames_per_leeftijdsgroep_tm_03102021.csv
%       weeks starting 2020-02-24 .. 2021-09-27 (i.e. up to Sun 3 Oct 2021)
%       age groups: 0-14, 15-19, ..., 85-89, 90+, Unknown   (18 groups)
%   COVID-19_ziekenhuis_ic_opnames_per_leeftijdsgroep.csv
%       weeks starting 2021-10-04 .. 2024-04-15 (last week has no NICE data)
%       age groups: 0-4, 5-9, 10-14, 15-19, ..., 90+, Unknown (20 groups)
%
% Columns (both files, ';' separated):
%   Date_of_statistics_week_start   Monday of the ISO week (the date to use)
%   Hospital_admission_notification hospital admissions by NOTIFICATION date (Osiris)
%   Hospital_admission              hospital admissions by ADMISSION date (NICE)
%   IC_admission_notification       ICU admissions by notification date (Osiris)
%   IC_admission                    ICU admissions by admission date (NICE)
%
% Data are weekly, so a season window cuts through the first/last week.
% weekRule = 'prorata' : each week contributes (days of the week inside the
%                        window)/7 of its count (assumes uniform within week).
% weekRule = 'start'   : a week counts fully if its Monday is inside the window.

clear; clc;

%% Settings
dataDir  = fullfile(pwd, 'Data', 'RIVM');
outFile  = fullfile(pwd, 'Output', 'rivm_seasonal_cumulative_admissions.csv');
weekRule = 'prorata';       % 'prorata' or 'start'
redownload = true;          % false = use files already in dataDir

baseURL = 'https://data.rivm.nl/covid-19/';
files   = {'COVID-19_ziekenhuis_ic_opnames_per_leeftijdsgroep_tm_03102021.csv', ...
           'COVID-19_ziekenhuis_ic_opnames_per_leeftijdsgroep.csv'};
measures = {'Hospital_admission','IC_admission', ...
            'Hospital_admission_notification','IC_admission_notification'};

if ~exist(dataDir,'dir'), mkdir(dataDir); end
if ~exist(fileparts(outFile),'dir'), mkdir(fileparts(outFile)); end

%% 1. Download
for k = 1:numel(files)
    f = fullfile(dataDir, files{k});
    if redownload || ~isfile(f)
        fprintf('Downloading %s ...\n', files{k});
        websave(f, [baseURL files{k}], weboptions('Timeout', 60));
    end
end

%% 2. Read
T = cell(1, numel(files));
for k = 1:numel(files)
    f    = fullfile(dataDir, files{k});
    opts = detectImportOptions(f, 'Delimiter', ';');
    opts = setvartype(opts, 'Age_group', 'string');
    opts = setvartype(opts, 'Date_of_statistics_week_start', 'datetime');
    opts = setvaropts(opts, 'Date_of_statistics_week_start', 'InputFormat', 'yyyy-MM-dd');
    opts = setvartype(opts, measures, 'double');     % empty cells -> NaN
    Tk   = readtable(f, opts);
    Tk   = Tk(:, [{'Date_of_statistics_week_start','Age_group'} measures]);
    Tk.source = repmat(k, height(Tk), 1);
    fprintf('%s: %d rows, weeks %s to %s, %d age groups\n', files{k}, height(Tk), ...
        datestr(min(Tk.Date_of_statistics_week_start)), ...
        datestr(max(Tk.Date_of_statistics_week_start)), numel(unique(Tk.Age_group)));
    T{k} = Tk;
end

%% 3. Harmonise age groups: new file splits 0-14 into 0-4, 5-9, 10-14
newT = T{2};
young = ismember(newT.Age_group, ["0-4","5-9","10-14"]);
newT.Age_group(young) = "0-14";
[g, wk, ag] = findgroups(newT.Date_of_statistics_week_start, newT.Age_group);
agg = table(wk, ag, 'VariableNames', {'Date_of_statistics_week_start','Age_group'});
for m = 1:numel(measures)
    % sum, but keep NaN if all values in a group are NaN
    agg.(measures{m}) = splitapply(@nansum_keepnan, newT.(measures{m}), g);
end
agg.source = repmat(2, height(agg), 1);
T{2} = agg;

%% 4. Merge, check overlap, drop duplicate (week, age group) rows
w1 = unique(T{1}.Date_of_statistics_week_start);
w2 = unique(T{2}.Date_of_statistics_week_start);
ov = intersect(w1, w2);
fprintf('Overlapping weeks between files: %d\n', numel(ov));
if ~isempty(ov)
    % keep the more recent file (source 2) for overlapping weeks
    for m = 1:numel(measures)
        a = T{1}(ismember(T{1}.Date_of_statistics_week_start, ov), :);
        b = T{2}(ismember(T{2}.Date_of_statistics_week_start, ov), :);
        fprintf('  %s in overlap: old %g, new %g\n', measures{m}, ...
            sum(a.(measures{m}),'omitnan'), sum(b.(measures{m}),'omitnan'));
    end
end
D = [T{1}; T{2}];
D = sortrows(D, {'Date_of_statistics_week_start','source'}, {'ascend','descend'});
[~, iu] = unique(D(:, {'Date_of_statistics_week_start','Age_group'}), 'rows', 'stable');
D = D(iu, :);
D = sortrows(D, {'Date_of_statistics_week_start','Age_group'});
gap = diff(unique(D.Date_of_statistics_week_start));
if any(days(gap) ~= 7), warning('Merged series has missing weeks.'); end
fprintf('Merged: %d rows, weeks %s to %s\n', height(D), ...
    datestr(min(D.Date_of_statistics_week_start)), datestr(max(D.Date_of_statistics_week_start)));

%% 5. Seasonal cumulative sums (1 Sep .. end of Feb)
wkStart = D.Date_of_statistics_week_start;
wkEnd   = wkStart + days(6);
dataFirst = min(wkStart);
% last week with complete admission-date data
dataLast  = max(wkEnd(~isnan(D.Hospital_admission)));

yrs = (year(dataFirst) - (month(dataFirst) < 9)) : (year(dataLast) - (month(dataLast) < 9));
ageGroups = [setdiff(unique(D.Age_group), "Unknown", 'stable'); "Unknown"];
ageGroups = sortAge(ageGroups);

rows = {};
for y = yrs
    s0 = datetime(y, 9, 1);
    s1 = datetime(y+1, 3, 1) - days(1);          % 28 or 29 Feb
    label = sprintf('%d/%d', y, y+1);
    covered = days(min(s1, dataLast) - max(s0, dataFirst)) + 1;
    total   = days(s1 - s0) + 1;
    partial = covered < total;
    if covered <= 0, continue; end

    switch weekRule
        case 'prorata'
            lo = max(wkStart, s0); hi = min(wkEnd, s1);
            w  = max(days(hi - lo) + 1, 0) / 7;
        case 'start'
            w  = double(wkStart >= s0 & wkStart <= s1);
        otherwise
            error('Unknown weekRule');
    end

    for a = [ageGroups; "Total"]'
        if a == "Total", idx = true(height(D),1); else, idx = D.Age_group == a; end
        vals = zeros(1, numel(measures));
        for m = 1:numel(measures)
            x = D.(measures{m})(idx); ww = w(idx);
            vals(m) = sum(x(ww > 0) .* ww(ww > 0), 'omitnan');
        end
        rows(end+1, :) = [{label, char(s0, 'yyyy-MM-dd'), char(s1, 'yyyy-MM-dd'), ...
                           char(a), partial, covered}, num2cell(vals)]; %#ok<SAGROW>
    end
end

R = cell2table(rows, 'VariableNames', [{'season','start','end','age_group', ...
                                        'partial','days_covered'}, measures]);
writetable(R, outFile);
fprintf('Saved %s\n', outFile);

%% 6. Print totals
tot = R(R.age_group == "Total", :);
disp(tot(:, [{'season','partial','days_covered'} measures]));

%% Wide table: hospital admissions (admission date) by age group x season
W = unstack(R(:, {'season','age_group','Hospital_admission'}), 'Hospital_admission', 'season');
disp(W);

%% ---- local functions ----
function s = nansum_keepnan(x)
    if all(isnan(x)), s = NaN; else, s = sum(x, 'omitnan'); end
end

function a = sortAge(a)
    lower = nan(size(a));
    for i = 1:numel(a)
        t = regexp(a(i), '^(\d+)', 'tokens', 'once');
        if ~isempty(t), lower(i) = str2double(t{1}); else, lower(i) = Inf; end
    end
    [~, o] = sort(lower);
    a = a(o);
end
