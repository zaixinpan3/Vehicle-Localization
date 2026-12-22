function data=prepareMississippiBaselineHorizons(data,lateral,cfg)
% Align measured returns once before splitting calibration and evaluation.
    h=data.highRate;
    [motion,segment]=integrateRecordedPlanarMotion(h.time, ...
        [h.longitudinalSpeed,lateral.lateralVelocity,h.yawRate],h.time,lateral.velocityValid);
    history=[];
    for k=1:numel(h.time)
        [data.lidarOverlap.sources{k},history]=localizationSupport.updateLocalizationSourceWindow( ...
            data.lidarOverlap.sources{k},h.time(k),motion(k,:),history,cfg,segment(k));
    end
end
