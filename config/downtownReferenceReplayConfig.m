function cfg=downtownReferenceReplayConfig()
% downtownReferenceReplayConfig Fixed protocol for independent-reference maps.
% Alternate covered acquisitions for mapping/query; keep original frame IDs.
% One reference pose initializes the first query; tracking has no reference.
% The observer is the MnCAV configuration with LMI-solved gains (same vehicle).
% The observer uses its common scan-to-map LiDAR score.
% Moving-start records lack stationary tilt alignment: sensor tilt is disabled.
    % The nominal design covers GNSS withdrawal. The recording supplies no GNSS packets.
    perception=perceptionConfig("Downtown");
    cfg=struct('featureNames',perception.featureNames, ...
        'initializationMode',"reference_pose_once",'motionStepSeconds',.01, ...
        'mapFrameParity',1,'queryFrameParity',0,'mapThinningResolutionM',.1, ...
        'sourceWindow',localizationSourceWindowConfig(),'overlap',overlapGradientConfig(), ...
        'replayVersion',"downtown-semantic-return-window-v19", ...
        'observer',mncavFullObserverConfig());
    cfg.mapPerceptionVersion="mounted-common-perception-v5";
    % Map poses are recorded in native LiDAR axes. Perception works in mount axes.
    % Remove rounding from the stored installation matrix for rigid frame conversion.
    mount=mississippiLidarMountConfig();
    [u,~,v]=svd(mount.rotation);
    cfg.perceptionToNative=validateLidarFrameCalibration(struct( ...
        'rotation',v*u.','translation',[0 0 0],'identifier',"downtown-mounted-to-front-ouster"));
    cfg.rmseTargets=struct('positionM',.1435,'headingDeg',1);
    cfg.tilt=lidarImuTiltConfig();cfg.tilt.mode="disabled";
    cfg.referenceKind="pseudo_ground_truth";
    cfg.evaluation="Same-drive interleaved disjoint acquisitions; neighboring observations and reference errors remain correlated";
end
