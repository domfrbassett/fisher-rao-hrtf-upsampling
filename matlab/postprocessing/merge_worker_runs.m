function merge_worker_runs(workerNames)
% MERGE_WORKER_RUNS  Combine parallel worker folders results/<name> into
% results/evaluation.
%
% Workers are listed in priority order: for every subject x method that a
% worker contains, all of its rows are taken from the LAST worker in the
% list that contains it, and that worker's tensor files overwrite earlier
% copies. A worker run for one method (run_evaluation("method", ...)) thus
% adds that method without touching the other methods' rows.
%
% Checks that every row of the protocol is present exactly once and that
% all observer rows used 300 repetitions.

    if nargin < 1
        workerNames = "evaluation_w" + string(1:15);
        hf = dir(fullfile(fileparts(fileparts(fileparts(mfilename("fullpath")))), "results", "evaluation_hf_w*"));
        hf = hf([hf.isdir]);
        workerNames = [workerNames, sort(string({hf.name}))];
    end
    root = fileparts(fileparts(fileparts(mfilename("fullpath"))));
    outRoot = fullfile(root, "results", "evaluation");
    if ~isfolder(outRoot)
        mkdir(outRoot);
    end

    summary = table();
    for name = string(workerNames)
        workerRoot = fullfile(root, "results", name);
        csv = fullfile(workerRoot, "full_evaluation_summary.csv");
        if ~isfile(csv)
            fprintf("Skipping %s (no summary)\n", name);
            continue;
        end
        t = readtable(csv, "TextType", "string");
        t.sourceWorker = repmat(name, height(t), 1);
        if ~isempty(summary)
            % Later workers take precedence for any subject x method they contain.
            covered = compose("%d|%s", t.subjectId, t.method);
            summary(ismember(compose("%d|%s", summary.subjectId, summary.method), covered), :) = [];
        end
        summary = [summary; t]; %#ok<AGROW>
        for sid = unique(t.subjectId).'
            src = fullfile(workerRoot, "metric_tensors", sprintf("subject_%04d", sid));
            dst = fullfile(outRoot, "metric_tensors", sprintf("subject_%04d", sid));
            if ~isfolder(dst)
                mkdir(dst);
            end
            files = dir(fullfile(src, "*.mat"));
            for f = files.'
                copyfile(fullfile(src, f.name), fullfile(dst, f.name));
            end
        end
    end

    protocol = jsondecode(fileread(fullfile(root, "ml_comparator_research", ...
        "comparator_protocol", "outputs", "hu_hrtfformer_protocol.json")));
    addpath(fullfile(root, "matlab"));
    nMethods = numel(fisher_rao_config(RunPerceptual=false).methods);
    nExpected = numel(protocol.testSubjectIds) * nMethods * numel(protocol.retentions);
    keys = compose("%d|%d|%s", summary.subjectId, summary.retainedDirections, summary.method);
    assert(height(summary) == nExpected && numel(unique(keys)) == nExpected, ...
        "Expected %d unique rows, found %d rows (%d unique).", nExpected, ...
        height(summary), numel(unique(keys)));
    completed = summary.perceptualStatus == "completed";
    assert(all(summary.perceptualTrials(completed) == 300), ...
        "Some observer rows were not run with 300 repetitions.");

    summary = sortrows(summary, ["retainedDirections", "method", "subjectId"], ...
        ["descend", "ascend", "ascend"]);
    writetable(summary, fullfile(outRoot, "full_evaluation_summary.csv"));
    writetable(table(double(protocol.testSubjectIds(:)), 'VariableNames', {'subjectId'}), ...
        fullfile(outRoot, "evaluation_subject_ids.csv"));
    fprintf("Merged %d rows into %s\n", height(summary), outRoot);
end
