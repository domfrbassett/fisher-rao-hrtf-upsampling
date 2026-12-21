function run_evaluation(phase, subjectIds, resultsName, methodName)
% RUN_EVALUATION  Entry point for the reported 41-subject SONICOM
% comparison (common 16 kHz cue band, fail-closed reconstructions, complete
% model-generated RANF/FSP-AE fields, one combined run for all methods).
%
%   run_evaluation("smoke")               one subject, all methods, 20 observer
%                                         repetitions -> results/evaluation_smoke
%   run_evaluation("fisher")              all rows: signal metrics and Fisher
%                                         tensors, no observer
%                                         -> results/evaluation_sequential
%   run_evaluation("perceptual")          fill in the Barumerli observer (300
%                                         repetitions) for the rows completed by
%                                         the "fisher" phase
%   run_evaluation("full", ids, name)     signal, Fisher and observer (300
%                                         repetitions) for a subset of subjects,
%                                         written to results/<name>; used to split
%                                         the study across parallel MATLAB
%                                         processes (merge with
%                                         matlab/postprocessing/merge_worker_runs.m)
%   run_evaluation("tensors", ids, name)  signal metrics and Fisher tensors,
%                                         including the reference-template cross
%                                         terms, without the observer, for the
%                                         given subjects (all if empty), written to
%                                         results/<name> (default
%                                         evaluation_tensors); read by
%                                         scripts/template_matched_sensitivity.py
%   run_evaluation("orders", ids, name)   as "tensors", with Gram matrices at SH
%                                         orders 4 to 11 -> results/<name>
%                                         (default evaluation_orders); read by
%                                         scripts/order_sensitivity.py
%   run_evaluation("method", ids, name, method)
%                                         "full" for one method only, with Gram
%                                         matrices at SH orders 4 to 11, written to
%                                         results/<name>; merged into
%                                         results/evaluation by merge_worker_runs
%   run_evaluation("observer", ids, name) Barumerli observer given the cue field
%                                         and cue noise of the reference tensor,
%                                         at the directions of the ellipse figure
%                                         (matlab/run_matched_observer.m) ->
%                                         results/<name> (default
%                                         matched_observer); checks
%                                         scripts/matched_observer.py
%
% The "fisher" and "perceptual" phases write to the same results folder and
% both resume from the checkpoint, so either can be interrupted and rerun.
% Settings are in matlab/fisher_rao_config.m.

    arguments
        phase (1, 1) string {mustBeMember(phase, ["smoke", "fisher", "perceptual", "full", "tensors", "orders", "method", "observer"])}
        subjectIds double = []
        resultsName (1, 1) string = "evaluation"
        methodName (1, 1) string = ""
    end

    root = string(fileparts(mfilename("fullpath")));
    addpath(char(fullfile(root, "matlab")));

    switch phase
        case "smoke"
            cfg = fisher_rao_config(ResultsName="evaluation_smoke", ...
                SubjectIds=10, RunPerceptual=true, PerceptualExperiments=20);
        case "fisher"
            cfg = fisher_rao_config(ResultsName="evaluation_sequential", ...
                RunPerceptual=false);
        case "perceptual"
            cfg = fisher_rao_config(ResultsName="evaluation_sequential", ...
                RunPerceptual=true, PerceptualOnly=true, ...
                PerceptualExperiments=300);
        case "tensors"
            if resultsName == "evaluation"
                resultsName = "evaluation_tensors";
            end
            cfg = fisher_rao_config(ResultsName=resultsName, ...
                SubjectIds=subjectIds, RunPerceptual=false);
        case "orders"
            if resultsName == "evaluation"
                resultsName = "evaluation_orders";
            end
            cfg = fisher_rao_config(ResultsName=resultsName, ...
                SubjectIds=subjectIds, RunPerceptual=false, ExportShOrders=4:11);
        case "method"
            assert(~isempty(subjectIds) && strlength(methodName) > 0, ...
                "Pass the subject IDs, the results name and the method.");
            cfg = fisher_rao_config(ResultsName=resultsName, ...
                SubjectIds=subjectIds, RunPerceptual=true, ...
                PerceptualExperiments=300, Methods=methodName, ExportShOrders=4:11);
        case "observer"
            if resultsName == "evaluation"
                resultsName = "matched_observer";
            end
            cfg = fisher_rao_config(ResultsName=resultsName, ...
                SubjectIds=subjectIds, RunPerceptual=false);
        case "full"
            assert(~isempty(subjectIds), "Pass the subject IDs for this worker.");
            cfg = fisher_rao_config(ResultsName=resultsName, ...
                SubjectIds=subjectIds, RunPerceptual=true, ...
                PerceptualExperiments=300);
    end

    fprintf("run_evaluation(%s) started %s\n", phase, ...
        string(datetime("now")));
    if phase == "observer"
        run_matched_observer(cfg);
    else
        run_fisher_rao_evaluation(cfg);
    end
    fprintf("run_evaluation finished %s\n", string(datetime("now")));

end
