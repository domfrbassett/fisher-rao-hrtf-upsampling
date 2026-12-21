function run_matched_observer(cfg)
% RUN_MATCHED_OBSERVER  Response covariance of the Barumerli (2023) observer
% given the cue field and cue noise of the reference Fisher tensor.
%
% For each subject, the template and the targets are the order-6 SH fit of
% the reference PGE, ILD and transformed-ITD features (as in
% evaluate_fisher_tensor_airm), evaluated on a Fibonacci grid of 45,000
% directions (0.9 deg spacing) above the lowest measured elevation, with
% sigma_spectral = cfg.sigmaMon, sigma_ild = cfg.sigmaILD and
% sigma_itd = cfg.sigmaITD. Two observers are simulated at the 96 directions
% of the ellipse figure, 300 MAP responses each:
%   matched  uniform prior, no sensorimotor scatter
%   full     prior 11.5 deg and sensorimotor scatter 14 deg
% Responses are mapped to the local tangent basis of the target with the
% spherical log map; the covariance uses local responses (great-circle error
% < 45 deg). The Fisher tensor of the same fit at the same directions is
% stored with them.
%
% Output: <cfg.resultsRoot>/subject_####.mat per subject (existing files are
% skipped, so an interrupted run resumes).

    nExperiments = 300;
    experimentsPerBatch = 5;
    gridSize = 45000;
    stages = struct("name", {"matched", "full"}, ...
        "sigmaPrior", {[], 11.5}, "sigmaMotor", {[], 14});

    configure_toolbox_paths(cfg);
    cleanup = activate_barumerli_compatibility(cfg); %#ok<NASGU>
    ensure_results_folder(cfg.resultsRoot);

    studyRoot = fileparts(fileparts(mfilename("fullpath")));
    plotted = readmatrix(fullfile(studyRoot, "matlab", "postprocessing", ...
        "plotted_directions.csv"));
    pc = [cosd(plotted(:, 2)) .* cosd(plotted(:, 1)), ...
          cosd(plotted(:, 2)) .* sind(plotted(:, 1)), sind(plotted(:, 2))];

    for subjectId = cfg.validationIds
        out = fullfile(cfg.resultsRoot, sprintf("subject_%04d.mat", subjectId));
        if isfile(out)
            continue;
        end
        tStart = tic;

        subjectCfg = cfg;
        subjectCfg.subjectIds = subjectId;
        target = preprocess_hrtf_dataset(load_dense_hrtf_dataset(subjectCfg), cfg);
        assert(isscalar(target), "Expected one SOFA field for subject %d.", subjectId);
        r = target.r;

        q = extract_fisher_cues(target, target, cfg);
        fit = fit_sh_cue_field(r, q, cfg);
        nMon = size(q, 2) - 2;

        dirs = fibonacci_directions(gridSize);
        dirs = dirs(dirs(:, 3) > min(r(:, 3)), :);
        template = cue_struct(real_sh_basis_cartesian(dirs, cfg.shOrder) * fit.coefficients, nMon);
        template.coords = barumerli2023_coordinates(dirs, 'cartesian');

        [~, idx] = max(pc * r.', [], 2);
        r0 = r(idx, :);
        [Y0, dX, dY, dZ] = real_sh_basis_cartesian(r0, cfg.shOrder);
        targets = cue_struct(Y0 * fit.coefficients, nMon);
        targets.coords = [];

        precision = diag(1 ./ [repmat(cfg.sigmaMon, 1, nMon), cfg.sigmaILD, cfg.sigmaITD] .^ 2);
        nDir = size(r0, 1);
        fisher = zeros(2, 2, nDir);
        for d = 1:nDir
            J = fit.coefficients.' * [dX(d, :).', dY(d, :).', dZ(d, :).'] * tangent_basis(r0(d, :).');
            fisher(:, :, d) = J.' * precision * J;
            fisher(:, :, d) = 0.5 * (fisher(:, :, d) + fisher(:, :, d).');
        end

        result = struct();
        for s = stages
            rng(subjectId, "twister");
            responses = zeros(nDir, 0, 3);
            remaining = nExperiments;
            while remaining > 0
                n = min(experimentsPerBatch, remaining);
                [~, doa] = barumerli2023('template', template, 'target', targets, ...
                    'num_exp', n, 'sigma_itd', cfg.sigmaITD, 'sigma_ild', cfg.sigmaILD, ...
                    'sigma_spectral', cfg.sigmaMon, 'sigma_prior', s.sigmaPrior, ...
                    'sigma_motor', s.sigmaMotor, 'MAP');
                responses = cat(2, responses, doa.estimations);
                remaining = remaining - n;
            end
            [covariance, localFraction, meanErrorTangentDeg] = local_covariance(responses, r0);
            result.(s.name) = struct("covariance", covariance, ...
                "localFraction", localFraction, "meanErrorTangentDeg", meanErrorTangentDeg);
        end

        plottedAzElDeg = plotted;
        directionsCartesian = r0;
        templateDirections = size(dirs, 1);
        elapsedSeconds = toc(tStart);
        save(out, "subjectId", "plottedAzElDeg", "directionsCartesian", "fisher", ...
            "result", "nExperiments", "templateDirections", "elapsedSeconds", "-v7.3");
        fprintf("Subject %d done in %.0f s %s\n", subjectId, elapsedSeconds, ...
            string(datetime("now")));
    end

end

function c = cue_struct(features, nMon)
    c.monaural = features(:, 1:nMon);
    c.ild = features(:, nMon + 1);
    c.itd = features(:, nMon + 2);
end

function r = fibonacci_directions(n)
    i = (0:n - 1).' + 0.5;
    z = 1 - 2 * i / n;
    phi = pi * (1 + sqrt(5)) * i;
    r = [sqrt(1 - z .^ 2) .* cos(phi), sqrt(1 - z .^ 2) .* sin(phi), z];
end

function [covariance, localFraction, meanErrorDeg] = local_covariance(responses, r0)
    nDir = size(r0, 1);
    covariance = nan(2, 2, nDir);
    localFraction = nan(nDir, 1);
    meanErrorDeg = nan(2, nDir);
    for d = 1:nDir
        rd = r0(d, :).';
        R = squeeze(responses(d, :, :));
        R = R ./ vecnorm(R, 2, 2);
        cosang = min(max(R * rd, -1), 1);
        ang = acos(cosang);
        local = rad2deg(ang) < 45;
        P = R - cosang * rd.';
        logmap = (P .* (ang ./ max(vecnorm(P, 2, 2), eps))) * tangent_basis(rd);
        logmapDeg = rad2deg(logmap(local, :));
        localFraction(d) = mean(local);
        if sum(local) >= 10
            covariance(:, :, d) = cov(logmapDeg);
            meanErrorDeg(:, d) = mean(logmapDeg, 1).';
        end
    end
end

function V = tangent_basis(r)
    if abs(r(3)) > 0.9
        a = [0; 1; 0];
    else
        a = [0; 0; 1];
    end
    u1 = cross(a, r); u1 = u1 / norm(u1);
    u2 = cross(r, u1); u2 = u2 / norm(u2);
    V = [u1, u2];
end
