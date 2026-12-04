function report=replayDowntownGnssFreeLocalization(datasetFolder,mapFile,outputFolder,lateralDesign,options)
% replayDowntownGnssFreeLocalization Actual synchronous localization cascade.
% GNSS absent from initialization through the last frame. Runtime reads only
% measured clouds/motion and a frozen map; evaluation reference is a separate
% scorer. One externally supplied reference pose initializes the first query.
% No reference trajectory is read here, including when initializing velocity.
% The current LiDAR channel is the
% scan-to-map Gaussian feature gradient against the same
% projected map; its source horizons are the matcher's (same deskew,
% perception, source window and odometry), built causally before the run.
    arguments
        datasetFolder
        mapFile
        outputFolder
        lateralDesign
        options.MetricObjective (1,1) string {mustBeMember(options.MetricObjective,["regional","spectralCeiling"])}
        options.InitialPosePacket (1,1) struct=struct()
        options.Theta (1,1) double {mustBeReal,mustBeFinite,mustBePositive}
    end
    setupVehicleLocalization();
    if ~isfolder(outputFolder),mkdir(outputFolder);end
    protocol=downtownReferenceReplayConfig();metadata=jsondecode(fileread(fullfile(datasetFolder,'metadata.json')));
    assert(metadata.measurementOnly && ~metadata.gnssExported && ~metadata.clock.referencePoseUsed);
    inputs=prepareDowntownMotionInputs(datasetFolder,lateralDesign);save(fullfile(outputFolder,'motion_inputs.mat'),'inputs','-v7.3');
    source=load(mapFile,'cloud');map=localizationSupport.projectSemanticProbabilityCloud(source.cloud,2);
    localizationSupport.validateRegistrationCalibration(map,struct('frameCalibration',protocol.perceptionToNative));
    [ids,native,t]=downtownReplayFrameSchedule(datasetFolder,inputs);n=numel(t);
    assert(n>=2 && isempty(intersect(ids,source.cloud.trainingFrameIndices)),'VehicleLocalization:EvaluationLeakage','Query acquisitions must not enter the map.');
    h=struct('time',t);
    for field=["longitudinalAcceleration","lateralAcceleration","yawRate"]
        h.(field)=interp1(inputs.highRate.time,inputs.highRate.(field),t);
    end
    m=inputs.globalMeasurements;
    h.longitudinalSpeed=interp1(m.time,m.longitudinalSpeed,t);
    lat=struct('time',t,'yawRate',interp1(m.time,m.yawRate,t),'lateralVelocity',interp1(m.time,m.lateralVelocity,t), ...
        'yawRateValid',interp1(m.time,double(m.yawRateValid),t)==1, ...
        'velocityValid',interp1(m.time,double(m.velocityValid),t)==1);
    lowSpeedContribution=interp1(m.time,double(m.lowSpeedMeasurement),t)>0;
    motion=interp1(inputs.highRate.time,inputs.motion,t);
    motionSegment=recordedMotionSegmentAt(inputs.highRate.time,inputs.motionSegment,t);
    cfg=protocol.observer;
    if isfield(options,'Theta'),cfg.invariantObserver.theta=options.Theta;end
    if isfield(options,'MetricObjective'),cfg.invariantObserver.metricObjective=options.MetricObjective;end
    prior=validateDowntownInitialPose(options.InitialPosePacket,ids(1),native(1));
    R=[cos(prior(3)),-sin(prior(3));sin(prior(3)),cos(prior(3))];v=R*[h.longitudinalSpeed(1);lat.lateralVelocity(1)];
    cfg.initialState=[prior(1);v(1);0;prior(2);v(2);0;prior(3)];
    Rmotion=[cos(motion(1,3)),-sin(motion(1,3));sin(motion(1,3)),cos(motion(1,3))];
    relativeXY=(motion(:,1:2)-motion(1,1:2))*Rmotion;
    deadReckoning=[prior(1:2)+relativeXY*R.',atan2(sin(prior(3)+motion(:,3)-motion(1,3)),cos(prior(3)+motion(:,3)-motion(1,3)))];
    data=struct('highRate',h);history=[];timings=zeros(n,3);
    p=perceptionConfig("Downtown");p.featureNames=protocol.featureNames;
    p.frameCalibration=protocol.perceptionToNative;
    sourceSettings=struct('perception',p,'sourceWindow',protocol.sourceWindow);
    sources=cell(n,1);deskewApplied=false(n,1);
    for k=1:n
        timerFrame=tic;frame=loadPointCloudFrame(fullfile(datasetFolder,'pointClouds.mat'),ids(k));[frame,deskewApplied(k)]=deskewDowntownMotionFrame(frame,inputs);
        frame=mountDowntownReferenceFrame(frame,p.frameCalibration);
        current=perceiveCoarseProbabilityCloud(frame,sourceSettings.perception);
        [sources{k},history]=localizationSupport.updateLocalizationSourceWindow(current,t(k),motion(k,:),history,sourceSettings.sourceWindow,motionSegment(k));
        timings(k,1)=toc(timerFrame);
        if mod(k,25)==0 || k==n,fprintf('overlap sources %s %d/%d\n',datasetFolder,k,n);end
    end
    sourcePreparationSeconds=sum(timings(:,1));
    data.lidarOverlap=struct('map',map,'sources',{sources},'valid',true(n,1),'config',protocol.overlap);
    [~,cfg]=synthesizeMncavInvariantDesign(cfg);
    timer=tic;estimate=runFullLocalizationObserver(data,cfg,LateralInputs=lat);runtime=toc(timer);
    accepted=estimate.diagnostics.lidarOverlap.available;overlapSeconds=estimate.diagnostics.lidarOverlap.seconds;overlapSeconds(~isfinite(overlapSeconds))=0;
    timings(:,2)=overlapSeconds;timings(:,3)=timings(:,1)+overlapSeconds;
    assert(estimate.diagnostics.packetCounts.gnssValid==0 && ~any(estimate.diagnostics.independentHeadingValid) ...
        && ~any(estimate.diagnostics.gnssPoseValid));
    estimate.diagnostics.referenceUsed=true; % One initialization pose, separately audited.
    estimate.diagnostics.referenceUsedForInitialization=true;
    estimate.diagnostics.referenceInitializationCount=1;
    estimate.diagnostics.referenceInitializationFrameIndex=ids(1);
    estimate.diagnostics.referenceUsedAfterInitialization=false;
    trajectory=array2table([ids,native,t,estimate.pose,deadReckoning,accepted,timings*1000], ...
        'VariableNames',{'frame_index','native_time_sec','elapsed_sec','x_m','y_m','yaw_rad','dead_reckoning_x_m','dead_reckoning_y_m','dead_reckoning_yaw_rad','accepted','perception_ms','overlap_ms','total_ms'});
    writetable(trajectory,fullfile(outputFolder,'trajectory.csv'));
    report=struct('frames',n,'replayVersion',protocol.replayVersion,'observerArchitecture',cfg.kind, ...
        'scaleSelection',cfg.invariantDesign.scaleSelection,'gainInputs',cfg.invariantDesign.inputs,'lidarChannel',"overlapGradient",'sourcePreparationSeconds',sourcePreparationSeconds, ...
        'durationSeconds',t(end)-t(1),'accepted',nnz(accepted), ...
        'gnssValidPackets',estimate.diagnostics.packetCounts.gnssValid,'gnssInitializationUsed',false, ...
        'lowSpeedMeasurementFrames',nnz(lowSpeedContribution & lat.velocityValid), ...
        'referenceUsedForInitialization',true,'referenceInitializationCount',1,'referenceUsedAfterInitialization',false, ...
        'initialPose',prior,'initialPosePacket',options.InitialPosePacket,'initializationMode',protocol.initializationMode, ...
        'initialization',"Exact first-query pseudo-reference pose once; velocities measured; no later reference or GNSS input", ...
        'featureNames',protocol.featureNames,'runtimeSeconds',runtime,'medianProcessingMs',median(timings(:,3))*1000, ...
        'nominalFusionLmiVerified',estimate.diagnostics.nominalFusionLmiVerified, ...
        'directionalLossLmiVerified',estimate.diagnostics.directionalLossLmiVerified, ...
        'motionModesCovered',estimate.diagnostics.motionModesCovered,'sampledSystemCertified',false, ...
        'mapFile',mapFile,'datasetFolder',datasetFolder,'trainingQueryOverlap',0,'evaluation',protocol.evaluation, ...
        'deskew',"Measured wheel/gyro/lateral planar motion within valid segments; otherwise acquired scan unchanged", ...
        'deskewAppliedFrames',nnz(deskewApplied),'currentScanOnlyFrames',nnz(motionSegment==0),'tiltMode',inputs.tiltMode, ...
        'motionReconstruction',inputs.reconstruction,'pointAlignment',inputs.pointAlignment, ...
        'referencePoint',"front LiDAR origin; unsurveyed point transport",'precisionFloorFrames',nnz(estimate.diagnostics.lidarPoseSupport.precisionMeetsFloor));
    save(fullfile(outputFolder,'estimate.mat'),'estimate','cfg','report','-v7.3');
    f=fopen(fullfile(outputFolder,'summary.json'),'w');fprintf(f,'%s\n',jsonencode(report,PrettyPrint=true));fclose(f);disp(report);
end
