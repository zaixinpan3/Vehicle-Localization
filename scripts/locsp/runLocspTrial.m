function metrics = runLocspTrial(root,route)
% Run the production observer on every post-initialization LOCSP sweep.
% CR1 and CR2 exchange maps. Other routes use same-pass keyframe maps and
% exclude those exact acquisitions from scoring. No trajectory alignment.
    arguments
        root (1,1) string
        route (1,1) double {mustBeInteger,mustBeInRange(route,1,7)}
    end
    project=setupVehicleLocalization();rng(20261130,'twister');
    external=fullfile(fileparts(project),'RobustVehicleLocalization','external');
    if exist('sdpvar','file')~=2,addpath(genpath(fullfile(external,'YALMIP')));end
    if exist('sedumi','file')~=2,addpath(genpath(fullfile(external,'sedumi')));end
    if exist('sqlp','file')~=2 || exist('mexmat','file')~=3
        roots=[fullfile(external,"sdpt3"),fullfile(fileparts(project),"collisionAvoidance","solver","sdpt3")];
        for sd=roots
            if isfile(fullfile(sd,"Solver","Mexfun","mexmat."+mexext))
                addpath(sd,fullfile(sd,'Solver'),fullfile(sd,'HSDSolver'),fullfile(sd,'Solver','Mexfun'));
                break
            end
        end
    end
    mapRoute=route;if route<=2,mapRoute=3-route;end
    here=fullfile(root,compose("CR%d",route));mapFolder=fullfile(root,compose("CR%d",mapRoute));
    [map,keypos,keys]=buildMap(mapFolder);d=load(fullfile(here,"prepared.mat"));
    trial=locspTrialConfig(d.antennaOffset);cfg=trial.global;
    [~,cfg]=synthesizeMncavInvariantDesign(cfg);
    lp=designLateralObserverGains(trial.lateral);
    t=d.motion(:,1);speed=d.motion(:,2);r=d.motion(:,6);
    clocks=load(fullfile(here,"sensors.mat"),"speed","steer","imu");
    speedOK=hasRecentPacket(clocks.speed(:,1),t,.05);
    steerOK=hasRecentPacket(clocks.steer(:,1),t,.05);
    imuOK=hasRecentPacket(clocks.imu(:,1),t,.15);
    motion=struct('dynamicValid',speedOK & steerOK & imuOK,'time',t,'longitudinalSpeed',max(speed,0),'steeringAngle',d.motion(:,3), ...
        'longitudinalAcceleration',d.motion(:,4),'lateralAcceleration',d.motion(:,5),'yawRate',r);
    lat=runLateralVelocityObserver(motion,lp,trial.lateral);
    packet=globalObserverMotionMeasurements(lat,speed,r);
    % Reverse travel is outside the forward dynamic design domain.
    reverse=speed<0 & speedOK & imuOK;
    packet.yawRate(reverse)=r(reverse);packet.yawRateValid(reverse)=true;
    accel=localizationSupport.transportPlanarAcceleration(d.motion(:,4:5),packet.yawRate,lat.yawRateRate,[0;.27]);
    native=struct('highRate',struct('time',t,'longitudinalSpeed',speed,'yawRate',r, ...
        'longitudinalAcceleration',accel(:,1),'lateralAcceleration',accel(:,2), ...
        'bodyVelocityValid',[speedOK,packet.velocityValid],'bodyAccelerationValid',imuOK));
    f=d.fix;native.gnss=struct('time',f(:,1),'valid',f(:,5)>=0 & all(isfinite(f(:,2:3)),2), ...
        'position',f(:,2:3),'delay',0);
    h=d.heading;
    if ~isempty(h)
        q=h(:,2:5);valid=all(isfinite(q),2) & abs(vecnorm(q,2,2)-1)<.01;
        yaw=pi/2-atan2(2*(q(:,4).*q(:,3)+q(:,1).*q(:,2)),1-2*(q(:,2).^2+q(:,3).^2));
        native.gnssHeading=struct('time',h(:,1),'heading',yaw,'valid',valid,'delay',0);
    end
    [aligned,~]=observerInternal.alignFrameClock(native,packet,cfg,t);
    heading=localizationSupport.headingMeasurements(aligned,t,cfg);
    [poseAtStart,hasPose]=locspReference(d,t(1));
    referenceSkew=0;
    if ~hasPose && d.reference(1,1)>t(1) && d.reference(1,1)-t(1)<=.15
        % At the leading file boundary one native INS packet can arrive after
        % the first sweep. Preserve its measured pose and report the time offset.
        referenceSkew=d.reference(1,1)-t(1);
        [poseAtStart,hasPose]=locspReference(d,d.reference(1,1));
    end
    if hasPose
        first=1;x=poseAtStart(1:2);psi=poseAtStart(3);initialSource="recorded_INSPVA";
    else
        fix=struct('values',aligned.gnss.position,'valid',aligned.gnss.valid,'availableAt',aligned.gnss.sourceRightTime);
        recovered=observerInternal.displacementHeading(t,fix,heading.valid, ...
            [speed,packet.lateralVelocity,packet.yawRate],packet.velocityValid & packet.yawRateValid, ...
            cfg.gnss.outputPoint.bodyOffset,1.5);
        yaw=recovered;yaw(heading.valid)=heading.heading(heading.valid);
        first=find(isfinite(yaw) & fix.valid,1);
        assert(~isempty(first),'LOCSP:NoInitialization','No valid recorded pose, heading or resolved displacement.');
        psi=yaw(first);x=localizationSupport.correctGnssOutputPoint(fix.values(first,:),[],psi,cfg.gnss.outputPoint);
        referenceSkew=NaN;initialSource="measured_displacement";
        if heading.valid(first),initialSource="receiver_heading";end
    end
    ids=(first:numel(t)).';
    vel=[cos(psi),-sin(psi);sin(psi),cos(psi)]*[speed(first);packet.lateralVelocity(first)];
    cfg.initialState=[x(1);vel(1);0;x(2);vel(2);0;psi;packet.yawRate(first)];
    [data,lateral]=observerInternal.alignFrameClock(native,packet,cfg,t(ids));
    [path,segment]=integrateRecordedPlanarMotion(t,[speed,packet.lateralVelocity,r],t, ...
        speedOK & imuOK & packet.velocityValid & packet.yawRateValid);
    source=loadSources(here,t,path,segment,first);
    data.lidarOverlap=struct('map',map,'sources',{source},'valid',true(size(ids)),'config',overlapGradientConfig());
    estimate=runFullLocalizationObserver(data,cfg,LateralInputs=lateral);
    [ref,valid]=locspReference(d);delta=estimate.pose-ref(ids,1:3);pos=hypot(delta(:,1),delta(:,2));
    yaw=rad2deg(atan2(sin(delta(:,3)),cos(delta(:,3))));
    use=valid(ids) & t(ids)>=t(first)+2;
    if route==mapRoute,use=use & ~ismember(ids,keys);end
    nearest=inf(size(ids));
    for j=1:size(keypos,1)
        nearest=min(nearest,hypot(ref(ids,1)-keypos(j,1),ref(ids,2)-keypos(j,2)));
    end
    lever=cfg.gnss.outputPoint.bodyOffset;psi=ref(ids,3);
    antenna=ref(ids,1:2)+[cos(psi)*lever(1)-sin(psi)*lever(2),sin(psi)*lever(1)+cos(psi)*lever(2)];
    gnssError=vecnorm(data.gnss.position-antenna,2,2);
    metrics=table();
    for window=["full_route","within_35m_of_map_keyframe"]
        selected=use & (window=="full_route" | nearest<=35);
        row=table(route,mapRoute,window,numel(t),numel(keys),numel(ids),nnz(selected), ...
            t(first)-t(1),nnz(valid),nnz(heading.valid),nnz(data.gnss.valid), ...
            nnz(estimate.diagnostics.lidarPoseSupport.correctionApplied), ...
            sqrt(mean(pos(selected).^2)),median(pos(selected)),prctile(pos(selected),95), ...
            max([NaN;pos(selected)],[],'omitnan'),sqrt(mean(yaw(selected).^2)), ...
            sqrt(mean(gnssError(selected & data.gnss.valid).^2)),size(d.heading,1),size(f,1), ...
            d.velodyneFrames,d.fitCount,initialSource,referenceSkew, ...
            'VariableNames',{'route','mapRoute','window','recordedScans','mapKeyframes','observerFrames', ...
            'scored','initializationSeconds','goodReferenceScans','receiverHeadingScans','gnssPositionScans', ...
            'lidarCorrectionScans','positionRmseM','positionMedianM','positionP95M','positionMaxM','headingRmseDeg', ...
            'receiverPositionRmseM','receiverHeadingPackets','receiverFixPackets','velodyneSweeps','roadPlaneFits','initialPoseSource','initialReferenceSkewS'});
        metrics=[metrics;row]; %#ok<AGROW>
    end
    writetable(metrics,fullfile(here,"metrics.csv"));disp(metrics);
end

function valid=hasRecentPacket(source,t,maximumAge)
    source=unique(source);last=interp1(source,source,t,'previous',NaN);
    last(t>source(end))=source(end);valid=t-last<=maximumAge;
end

function sources=loadSources(folder,t,path,segment,start)
% Keep the window across disk blocks, starting at the initialization sweep.
    window=localizationSourceWindowConfig();history=[];
    sources=cell(numel(t)-start+1,1);
    for first=1:32:numel(t)
        block=load(fullfile(folder,"features",compose("returns_%06d.mat",first)),"sources");
        for k=max(start,first):first+numel(block.sources)-1
            [sources{k-start+1},history]=localizationSupport.updateLocalizationSourceWindow( ...
                block.sources{k-first+1},t(k),path(k,:),history,window,segment(k));
        end
    end
end

function [map,keypos,ids]=buildMap(folder)
    d=load(fullfile(folder,"prepared.mat"));[ref,valid]=locspReference(d);ids=locspMapKeyframes(ref,valid);
    assert(~isempty(ids),'LOCSP:MissingMapReference','No solution-good map keyframes.');
    keypos=ref(ids,1:2);p=perceptionConfig("LOCSP","offline");names=p.featureNames;
    points=cell(numel(names),numel(ids));n=0;
    for first=1:32:size(ref,1)
        b=load(fullfile(folder,"features",compose("returns_%06d.mat",first)),"points","isKey");
        nk=nnz(b.isKey);points(:,n+(1:nk))=b.points(:,b.isKey);n=n+nk;
    end
    cfg=featureMapBuildConfig();cfg.featureNames=names;cfg.frameCalibration=p.frameCalibration;
    cfg.temporalMap.frameCalibration=p.frameCalibration;cfg.logEnabled=false;
    obs=struct('featureNames',names,'frameIndices',ids.','frameCalibration',p.frameCalibration, ...
        'pointsByFeatureFrame',{points});
    map=localizationSupport.projectSemanticProbabilityCloud(temporalMapToProbabilityCloud(buildSlidingWindowMap(obs,cfg)),2);
    assert(map.components.numComponents>0,'LOCSP:EmptyMap','No published map components.');
end
