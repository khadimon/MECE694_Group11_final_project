% export_fuzzy_rules.m
% Writes the Mamdani rule base as a LaTeX table (fuzzy_rules.tex).
%
% HOW TO RUN: put this file in src/, set MATLAB's current folder to the
% project root (same as for the other scripts), then run:
%     run('src/exposure_v2.m')
%     run('src/export_fuzzy_rules.m')
% The script finds the fuzzy system automatically: first in the workspace,
% then in data/exposure_v2.mat, then in any .fis file in the project.

% ---------- find the fuzzy inference system ----------
fis = [];
vars = whos;
for k = 1:numel(vars)
    if any(strcmp(vars(k).class, {'mamfis', 'sugfis'}))
        fis = eval(vars(k).name);
        fprintf('Using FIS variable "%s" from the workspace.\n', vars(k).name);
        break
    end
end
if isempty(fis) && isfile(fullfile('data', 'exposure_v2.mat'))
    S = load(fullfile('data', 'exposure_v2.mat'));
    fn = fieldnames(S);
    for k = 1:numel(fn)
        if isa(S.(fn{k}), 'mamfis') || isa(S.(fn{k}), 'sugfis')
            fis = S.(fn{k});
            fprintf('Using "%s" from data/exposure_v2.mat.\n', fn{k});
            break
        end
    end
end
if isempty(fis)
    d = dir(fullfile('**', '*.fis'));
    if ~isempty(d)
        fis = readfis(fullfile(d(1).folder, d(1).name));
        fprintf('Using %s.\n', fullfile(d(1).folder, d(1).name));
    end
end
if isempty(fis)
    error(['No fuzzy inference system found. Set the current folder to the project root, ' ...
           'run exposure_v2.m in this same MATLAB session, then run this script again. ' ...
           'If exposure_v2.m applies the rules with its own code (no mamfis/addRule), ' ...
           'the rules must be copied into the table by hand.']);
end
assert(numel(fis.Inputs) == 3, 'Expected 3 inputs (slope, forest, overhead).');

% ---------- build the rule grid ----------
clean = @(c) strrep(string(c), '_', ' ');            % "very_steep" -> "very steep"
s   = clean({fis.Inputs(1).MembershipFunctions.Name});
f   = clean({fis.Inputs(2).MembershipFunctions.Name});
o   = clean({fis.Inputs(3).MembershipFunctions.Name});
out = clean({fis.Outputs(1).MembershipFunctions.Name});

T = repmat("--", numel(s), numel(f), numel(o));      % "--" = no rule
for r = 1:numel(fis.Rules)
    a = fis.Rules(r).Antecedent;
    c = fis.Rules(r).Consequent;
    if any(a <= 0) || c <= 0
        warning('Rule %d uses NOT or "don''t care" terms; add it to the table by hand.', r);
        continue
    end
    T(a(1), a(2), a(3)) = out(c);
end
fprintf('%d rules found.\n', numel(fis.Rules));

% ---------- write LaTeX ----------
fid = fopen('fuzzy_rules.tex', 'w');
fprintf(fid, '\\begin{table}[h!]\n\\centering\n\\small\n');
fprintf(fid, '\\caption{Fuzzy rule base (%d rules). Each cell is the output exposure class for IF slope AND forest AND overhead.}\n', numel(fis.Rules));
fprintf(fid, '\\label{tab:rules}\n\\begin{tabular}{ll%s}\n\\toprule\n', repmat('c', 1, numel(o)));
fprintf(fid, ' & & \\multicolumn{%d}{c}{Overhead exposure} \\\\\n', numel(o));
fprintf(fid, '\\cmidrule(lr){3-%d}\n', 2 + numel(o));
fprintf(fid, 'Slope & Forest & %s \\\\\n\\midrule\n', join(o, ' & '));
for i = 1:numel(s)
    for j = 1:numel(f)
        if j == 1, lab = s(i); else, lab = ""; end
        fprintf(fid, '%s & %s & %s \\\\\n', lab, f(j), join(reshape(T(i,j,:), 1, []), ' & '));
    end
    if i < numel(s), fprintf(fid, '\\midrule\n'); end
end
fprintf(fid, '\\bottomrule\n\\end{tabular}\n\\end{table}\n');
fclose(fid);
fprintf('Saved %s - put it in the same folder as the report .tex file.\n', fullfile(pwd, 'fuzzy_rules.tex'));