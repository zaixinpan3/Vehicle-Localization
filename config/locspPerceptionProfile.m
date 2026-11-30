function cfg = locspPerceptionProfile(executionMode)
% LOCSP Renault Zoe. Input is the leveled, fused base-link cloud.
    cfg = perceptionConfig("Downtown", executionMode);
    values = jsondecode(fileread(fullfile(fileparts(mfilename("fullpath")), "locspCalibration.json")));
    cfg.frameCalibration = lidarFrameCalibrationConfig();
    % LOCSP preprocessing already crops the vehicle footprint in base-link axes.
    cfg.voxel.exclusionHalfSize = 0;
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
    % Pooled XY moments retain a slender shaft split by a pillar boundary.
    shaftRadius=cfg.voxel.voxelSize(1)/2;
    dense=cfg.downtownStructure.denseRecovery;
    shaft = struct('feature',{'population_r1_count','population_r1_verticalVariance', ...
        'population_r1_horizontalVariance','height','whole_r1_principalVerticalComponent'}, ...
        'operator',{'>=','>=','<=','>=','>='}, ...
        'threshold',{dense.minPoints,0.50^2,shaftRadius^2,0.50,cosd(dense.maxAxisTiltDegrees)});
    % A shaft concentrated in one pillar can stand beside lower clutter.
    % Measure its axis on that pillar when it holds most neighboring returns.
    shape=cfg.downtownStructure.pointShape;
    shaftSeed=struct('feature',{'count','height', ...
        'whole_r0_principalVarianceFraction','whole_r0_principalVerticalComponent'}, ...
        'operator',{'>=','>=','>=','>='}, ...
        'threshold',{dense.minPoints,shape.minHeightMeters, ...
        shape.minPrincipalVarianceFraction,cosd(dense.maxAxisTiltDegrees)});
    cfg.downtownCandidates.precisionFilter.rules.shaftSeed=shaftSeed;
    majority=struct('feature','population_r1_centerCountFraction','operator','>','threshold',0.5);
    dominantShaft=struct('allOf',{{shaftSeed,majority}});
    inherited=cfg.downtownCandidates.precisionFilter.rules.pole;
    cfg.downtownCandidates.precisionFilter.rules.pole=struct('anyOf',{{inherited,shaft,dominantShaft}});
    cfg.downtownStructure.splitShaftRadiusMeters=shaftRadius;
    cfg.facadePanel=cfg.facadeSurface.completion;
    cfg.groundSegmentation.slopeGridPriorHeight = values.groundHeightM;
    cfg.groundSegmentation.groundSeedMaxZ = values.groundHeightM;
    cfg.groundFeatures.curb.extractionHeightStepMinMeters = values.curbStepMinM;
    cfg.downtownCurb.surfaceCheck.minStep = values.curbStepMinM;
    cfg.downtownCurb.bendStep.minStep = values.curbStepMinM;
end
