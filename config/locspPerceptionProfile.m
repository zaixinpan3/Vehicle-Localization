function cfg = locspPerceptionProfile(executionMode)
% LOCSP Renault Zoe. Input is the leveled, fused base-link cloud.
    cfg = perceptionConfig("Downtown", executionMode);
    values = jsondecode(fileread(fullfile(fileparts(mfilename("fullpath")), "locspCalibration.json")));
    cfg.frameCalibration = lidarFrameCalibrationConfig();
    cfg.featureNames = ["curb","pole","facade"];
    cfg.groundSegmentation.slopeGridPriorHeight = values.groundHeightM;
    cfg.groundSegmentation.groundSeedMaxZ = values.groundHeightM;
    cfg.groundFeatures.curb.extractionHeightStepMinMeters = values.curbStepMinM;
    cfg.downtownCurb.surfaceCheck.minStep = values.curbStepMinM;
    cfg.downtownCurb.bendStep.minStep = values.curbStepMinM;
end
