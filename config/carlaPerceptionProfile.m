function cfg=carlaPerceptionProfile(cfg)
% CARLA roof LiDAR calibration in the sensor frame.
    cfg.groundSegmentation.slopeGridPriorHeight = -cfg.frameCalibration.translation(3);
    cfg.groundFeatures.curb.extractionHeightStepMinMeters = 0.040;
    cfg.downtownCurb.surfaceCheck.minStep = 0.040;
    cfg.downtownCurb.bendStep.minStep = 0.040;
    cfg.facadeSurface.seed.minimumPatchHeight = 2.48;
    cfg.facadeSurface.seed.minimumColumnHeight = 2.48;
end
