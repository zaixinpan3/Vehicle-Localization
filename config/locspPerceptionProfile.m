function cfg = locspPerceptionProfile(executionMode)
% LOCSP Renault Zoe. Input is the leveled, fused base-link cloud.
    cfg = perceptionConfig("Downtown", executionMode);
    values = jsondecode(fileread(fullfile(fileparts(mfilename("fullpath")), "locspCalibration.json")));
    cfg.frameCalibration = lidarFrameCalibrationConfig();
    cfg.featureNames = ["curb","pole","facade"];
    % Admit an additional facade morphology from locally vertical
    % planar neighborhoods. Variance limits are in square meters.
    verticalPlane = struct( ...
        'feature', {'whole_r2_smallestVariance','whole_r2_middleVariance', ...
                    'whole_r2_normalVerticalComponent','whole_r2_varZZ'}, ...
        'operator', {'<=','>=','<=','>='}, ...
        'threshold', {0.10^2,0.09^2,sind(15),0.40^2});
    inherited=cfg.downtownCandidates.precisionFilter.rules.facade;
    cfg.downtownCandidates.precisionFilter.rules.facade=struct('anyOf',{{inherited,verticalPlane}});
    cfg.facadePanel=cfg.facadeSurface.completion;
    cfg.groundSegmentation.slopeGridPriorHeight = values.groundHeightM;
    cfg.groundSegmentation.groundSeedMaxZ = values.groundHeightM;
    cfg.groundFeatures.curb.extractionHeightStepMinMeters = values.curbStepMinM;
    cfg.downtownCurb.surfaceCheck.minStep = values.curbStepMinM;
    cfg.downtownCurb.bendStep.minStep = values.curbStepMinM;
end
