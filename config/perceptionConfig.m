function cfg = perceptionConfig(dataset, executionMode)
% Configure one pillar detector for mapping and localization.
% Sensor profiles supply the measured frame, numeric thresholds and output channels.
    if nargin < 1 || isempty(dataset), dataset = "Mississippi"; end
    if nargin < 2 || isempty(executionMode), executionMode = "coarseProbabilityCloud"; end
    dataset = lower(string(dataset));
    if dataset == "missisipi", dataset = "mississippi"; end
    assert(isscalar(dataset) && ismember(dataset, ...
        ["mississippi","downtown","carla","kitti","nuscenes","locsp"]), "Unknown perception dataset profile.");

    cfg.executionMode = string(executionMode);
    cfg.executionBackend = "auto";
    cfg.compactGroundRaster = true;
    cfg.voxel = pillarGridConfig(cfg.executionMode);
    spacing = cfg.voxel.voxelSize(1);
    cfg.groundSegmentation = groundSegmentationConfig(spacing);
    cfg.groundFeatures = groundFeatureConfig(spacing);
    cfg.groundFeatures.collectPillarDistributionShape = true;
    cfg.offGroundFeatures = structuralPillarConfig(spacing);
    cfg.offGroundFeatures.pillarStatistics = struct('facadeMinimumPoints',1,'facadeMinimumHeight',0.10);
    cfg.facadeSurface = facadeSurfaceConfig(spacing);
    cfg.downtownCurb = downtownCurbConfig(spacing);
    cfg.downtownStructure = downtownStructuralConfig(spacing);
    for field = string(fieldnames(cfg.downtownCurb.groundOverrides)).'
        cfg.groundFeatures.curb.(field) = cfg.downtownCurb.groundOverrides.(field);
    end
    cfg.curbBoundary = curbBoundaryGeometryConfig();
    cloud = coarseSemanticProbabilityCloudConfig(cfg.voxel);
    cfg.coarseProbabilityCloud = rmfield(cloud,"semanticNames");
    cfg.featureNames = ["curb","pole","facade"];
    cfg.frameCalibration = lidarFrameCalibrationConfig();
    cfg.offGroundFeatures.trafficSignIntensityThreshold = 1600;
    switch dataset
        case "downtown"
            cfg.featureNames = cloud.semanticNames;
        case "mississippi"
            cfg.frameCalibration = lidarFrameCalibrationConfig(dataset);
            cfg.featureNames = cloud.semanticNames;
            cfg.offGroundFeatures.trafficSignIntensityThreshold = 1800;
            cfg.downtownStructure.exposedShaftMinimumPoints = 16;
        case "carla"
            cfg.frameCalibration = lidarFrameCalibrationConfig(dataset);
            cfg = carlaPerceptionProfile(cfg);
        case "nuscenes"
            cfg.groundFeatures.curb.extractionHeightStepMinMeters = 0.035;
            cfg.groundSegmentation.slopeGridPriorHeight = 0.01;
        case "kitti"
            cfg.featureNames = ["pole","facade"];
            if cfg.executionMode == "offline"
                % Partially visible shafts can have just one return per height layer.
                cfg.downtownStructure.pointShape.minHeightMeters = 1.2;
                cfg.downtownStructure.exposedShaftMinimumPoints = 16;
                cfg.downtownStructure.slice.minimumCandidateLayers = 3;
                cfg.downtownStructure.slice.minimumLayerPoints = 1;
                cfg.downtownStructure.candidate.poleCoreMinRunLayerThreshold = 3;
            end
        case "locsp"
            values = jsondecode(fileread(fullfile(fileparts(mfilename("fullpath")), "locspCalibration.json")));
            cfg.voxel.exclusionHalfSize = 0; % Already removed in base-link axes.
            cfg.groundSegmentation.slopeGridPriorHeight = values.groundHeightM;
            cfg.groundFeatures.curb.extractionHeightStepMinMeters = values.curbStepMinM;
            cfg.downtownCurb.surfaceCheck.minStep = values.curbStepMinM;
            cfg.downtownCurb.bendStep.minStep = values.curbStepMinM;
    end
    cfg.downtownCandidates = downtownCandidateConfig(spacing,cfg.downtownStructure);
    if dataset=="kitti"
        % Retain partial shaft observations and adjacent support cells that
        % pass the same pooled verticality and radial-spread checks.
        cfg.offGroundFeatures.pillarStatistics.poleMinimumHeight = 1.0;
        cfg.downtownCandidates.poleDistributionGate.minimumVerticalVarianceFraction = 0.95;
        cfg.downtownCandidates.poleDistributionGate.maximumRadialVariance = 0.12^2;
    end
    cfg.groundSegmentation.groundSeedMaxZ = cfg.groundSegmentation.slopeGridPriorHeight;
    cfg.facadeSurface.trafficSignIntensityThreshold = cfg.offGroundFeatures.trafficSignIntensityThreshold;
end
