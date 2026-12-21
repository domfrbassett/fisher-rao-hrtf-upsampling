function [q, itdMode, features] = extract_fisher_cues(field, layoutField, cfg)
% Construct the deterministic Fisher cue vector with the Barumerli feature
% extractor: [PGE_left, PGE_right, ILD, transformed_ITD]. Every evaluated
% field (measured, SUpDEq or external comparator) is an HRIR field with
% interaural delays, so the ITD is the MaxIACCe-transformed ITD of AMT.

    assert(cfg.fisher.featureSpace == "pge", ...
        "The Fisher implementation requires Barumerli PGE features.");
    assert(isfield(field, "hasInterauralDelay") && ...
        field.hasInterauralDelay && ~isempty(field.hrir), ...
        "Fisher cue extraction requires an HRIR field with interaural delays.");
    featureDtf = convert_field_to_dtf_sofa(field, layoutField, cfg);
    features = barumerli2023_featureextraction(featureDtf, ...
        'target', char(cfg.fisher.featureSpace), 'fhigh', cue_band_fhigh(cfg));
    assert_barumerli_target_coordinates(features, layoutField.r, ...
        cfg.uniqueDirectionTolerance);

    monaural = double(features.monaural);
    ild = double(features.ild);
    itd = double(features.itd);
    itdMode = "barumerli_maxiacce";

    q = [monaural, ild, itd];
    assert(all(isfinite(q), "all"), ...
        "Barumerli cue extraction returned non-finite features.");

end
