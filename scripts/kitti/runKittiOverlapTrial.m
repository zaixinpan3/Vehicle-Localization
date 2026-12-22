function [report,estimate,trial]=runKittiOverlapTrial(datasetFolder,outputFolder)
% runKittiOverlapTrial Same-drive, same-scan evaluation on a KITTI Raw drive.
% The map uses every synchronized scan at its recorded OXTS pose. Localization
% processes the same scans in order with LiDAR, OXTS forward/left speed and
% inertial outputs. Each synthetic GNSS pose at the OXTS origin is drawn
% from the reference plus independent Gaussian errors at that epoch.
% The original OXTS pose supplies the initial pose, map and scoring reference.
    setupVehicleLocalization();if ~isfolder(outputFolder),mkdir(outputFolder);end
    packetFiles=dir(fullfile(datasetFolder,'oxts','data','*.txt'));
    assert(numel(packetFiles)>=4,'VehicleLocalization:MissingKittiData','Require KITTI Raw OXTS and LiDAR files.');
    packets=zeros(numel(packetFiles),30);ids=zeros(numel(packetFiles),1);
    for k=1:numel(packetFiles)
        ids(k)=str2double(erase(packetFiles(k).name,'.txt'));
        value=readmatrix(fullfile(packetFiles(k).folder,packetFiles(k).name));
        assert(numel(value)==30,'VehicleLocalization:InvalidKittiPacket','Require the 30-field OXTS format.');packets(k,:)=value(:).';
    end
    [ids,order]=sort(ids);packets=packets(order,:);
    stamps=string(readlines(fullfile(datasetFolder,'oxts','timestamps.txt')));stamps(stamps=="")=[];
    times=datetime(stamps,'InputFormat','yyyy-MM-dd HH:mm:ss.SSSSSSSSS');t=seconds(times-times(1));t=t(ids+1);
    lidarStamps=string(readlines(fullfile(datasetFolder,'velodyne_points','timestamps.txt')));lidarStamps(lidarStamps=="")=[];
    lidarTimes=datetime(lidarStamps,'InputFormat','yyyy-MM-dd HH:mm:ss.SSSSSSSSS');
    packetOffset=seconds(times(ids+1)-lidarTimes(ids+1));
    calibration=readKittiCalibration(fullfile(fileparts(datasetFolder),'calib_imu_to_velo.txt'));
    imuFromVelo=inv(calibration);reference=referencePoses(packets);
    n=numel(ids);
    p=perceptionConfig("KITTI","offline");names=p.featureNames;
    mapCfg=featureMapBuildConfig();mapCfg.frameCalibration=p.frameCalibration;mapCfg.featureNames=names;
    mapCfg.temporalMap.frameCalibration=p.frameCalibration;mapCfg.logEnabled=false;
    observations=struct('featureNames',names,'frameIndices',ids.', ...
        'frameCalibration',p.frameCalibration,'pointsByFeatureFrame',{cell(numel(names),n)});
    timer=tic;counts=zeros(n,numel(names));
    for j=1:n
        xyz=readKittiScan(datasetFolder,ids(j),imuFromVelo);
        % Mapping may use all reference attitude; query attitude is reconstructed
        % separately from gyros after a single initial tilt below.
        Rtilt=kittiTiltRotation(packets(j,4),packets(j,5));level=xyz*Rtilt.';
        perception=perceiveFrame(asFrame(level),p);R=rotation(reference(j,3));
        globalXYZ=[level(:,1:2)*R.'+reference(j,1:2),level(:,3)+reference(j,4)];
        for c=1:numel(names)
            points=globalXYZ(logical(perception.featureMasks.(names(c))),:);counts(j,c)=size(points,1);
            if ~isempty(points)
                resolution=mapCfg.temporalMap.defaultParams.representativeResolution;
                [~,keep]=unique(floor(points(:,1:2)/resolution),'rows','stable');points=points(keep,:);
            end
            observations.pointsByFeatureFrame{c,j}=points;
        end
        if mod(j,20)==0 || j==n,fprintf('KITTI mapping %d/%d\n',j,n);end
    end
    map=localizationSupport.projectSemanticProbabilityCloud(temporalMapToProbabilityCloud(buildSlidingWindowMap(observations,mapCfg)),2);
    mappingSeconds=toc(timer);clear observations;
    % vf and vl are horizontal velocities in forward/left coordinates.
    sensors=struct('time',t-t(1),'bodyAcceleration',packets(:,12:14), ...
        'bodyAngularRate',packets(:,18:20),'velocity',packets(:,9:10));
    initial=struct('pose',reference(1,1:3), ...
        'tilt',packets(1,4:5),'velocity',sensors.velocity(1,:));
    initial.velocity(~isfinite(initial.velocity))=0;
    worldVelocity=rotation(initial.pose(3))*initial.velocity.';
    [h,l,tilt]=motionInputs(sensors,initial.tilt);
    p=perceptionConfig("KITTI");
    sources=cell(n,1);timer=tic;
    window=localizationSourceWindowConfig();history=[];
    [path,segment]=integrateRecordedPlanarMotion(h.time,[h.longitudinalSpeed,l.lateralVelocity,h.yawRate], ...
        h.time,l.velocityValid & l.yawRateValid);
    for j=1:n
        xyz=readKittiScan(datasetFolder,ids(j),imuFromVelo);
        scan=perceiveSemanticReturns(asFrame(xyz*kittiTiltRotation(tilt(j,1),tilt(j,2)).'),p);
        [sources{j},history]=localizationSupport.updateLocalizationSourceWindow( ...
            scan,h.time(j),path(j,:),history,window,segment(j));
        if mod(j,20)==0 || j==n,fprintf('KITTI query perception %d/%d\n',j,n);end
    end
    perceptionSeconds=toc(timer);
    cfg=mncavFullObserverConfig();cfg.kind="kitti-global-overlap-transfer-trial";
    cfg.gnss.outputPoint=struct('bodyOffset',[0;0],'bodyCovariance',zeros(2), ...
        'headingStdRad',0,'identifier',"coincident-output-points");
    [design,cfg]=synthesizeMncavInvariantDesign(cfg);
    cfg.initialState=[initial.pose(1);worldVelocity(1);0;initial.pose(2);worldVelocity(2);0;initial.pose(3)];
    data=struct('highRate',h,'lidarOverlap',struct('map',map,'sources',{sources}, ...
        'valid',true(n,1),'config',overlapGradientConfig()));
    [data.gnss,gnssModel]=syntheticGnss(reference(:,1:3),sensors.time);
    timer=tic;estimate=runFullLocalizationObserver(data,cfg,LateralInputs=l);observerSeconds=toc(timer);
    trial=struct('data',data,'lateral',l,'config',cfg,'reference',reference(:,1:3));
    errors=estimate.pose-reference(:,1:3);errors(:,3)=atan2(sin(errors(:,3)),cos(errors(:,3)));
    distance=hypot(errors(:,1),errors(:,2));tracking=sensors.time>=2;
    metrics=table(["all";"after_2s"],[n;nnz(tracking)], ...
        [sqrt(mean(distance.^2));sqrt(mean(distance(tracking).^2))], ...
        [median(distance);median(distance(tracking))], ...
        [prctile(distance,95);prctile(distance(tracking),95)], ...
        [max(distance);max(distance(tracking))], ...
        rad2deg([sqrt(mean(errors(:,3).^2));sqrt(mean(errors(tracking,3).^2))]), ...
        'VariableNames',{'window','frames','position_rmse_m','position_median_m','position_p95_m','position_max_m','heading_rmse_deg'});
    writetable(metrics,fullfile(outputFolder,'metrics.csv'));
    report=struct('datasetFolder',string(datasetFolder),'trainingFrames',ids.', ...
        'queryFrames',ids.','trainingQueryOverlap',n, ...
        'evaluationProtocol',"Same drive and identical scans for mapping and localization", ...
        'mappingSeconds',mappingSeconds,'perceptionSeconds',perceptionSeconds,'observerSeconds',observerSeconds, ...
        'mapComponents',map.components.numComponents,'mappingFeatureCounts',sum(counts,1), ...
        'featureNames',names,'reference',"KITTI OXTS GPS/INS at the IMU origin; not independent absolute truth", ...
        'runtimeInputs',"LiDAR, OXTS vf/vl and body IMU, synthetic GNSS position and heading; recorded initial pose and tilt", ...
        'navigationVelocityUsed',true,'referenceUsedForSyntheticGnss',true,'cleanPoseFeedbackUsed',false,'wheelSpeedUsed',false,'steeringUsed',false, ...
        'bodyVelocityValid',estimate.diagnostics.packetCounts.bodyVelocityValid, ...
        'syntheticGnss',gnssModel,'gnssPoseUpdates',nnz(estimate.diagnostics.gnssPoseValid), ...
        'lidarAvailable',nnz(estimate.diagnostics.lidarOverlap.available),'sourceWindow',window, ...
        'deskew',"Disabled for map and queries; motion distortion remains", ...
        'clock',"Synchronized packet/frame indices on the native OXTS timestamps; one joint update per synchronized scan", ...
        'packetMinusLidarTimestampRangeS',[min(packetOffset),max(packetOffset)], ...
        'perceptionProfile',"KITTI "+strjoin(names," and ")+" profile in the leveled OXTS frame", ...
        'lateralObserverUsed',false,'bodyYawRateSource',"Tilt-compensated OXTS body gyros", ...
        'bodyYawRateValid',estimate.diagnostics.packetCounts.upstreamYawRateValid, ...
        'intrinsicPredictionUsesImu',false,'developmentTrial',true, ...
        'initialization',initial,'gainInputs',localizationSupport.invariantInputs(cfg), ...
        'gainDesign',cfg.invariantDesign,'gainVerification',design.verification,'metrics',table2struct(metrics), ...
        'actualOverlapOperatorLmiVerified',false,'sampledSystemCertified',false,'officialOdometryBenchmark',false);
    f=fopen(fullfile(outputFolder,'summary.json'),'w');fprintf(f,'%s\n',jsonencode(report,PrettyPrint=true));fclose(f);
    fig=figure('Visible','off','Color','white','Position',[100,100,900,700]);tiledlayout(2,1,TileSpacing="compact");nexttile;
    plot(reference(:,1),reference(:,2),'k-',estimate.position(:,1),estimate.position(:,2),'b-');axis equal;axis tight;grid on;
    legend('OXTS reference','Overlap observer');xlabel('East (m)');ylabel('North (m)');
    nexttile;plot(sensors.time,distance);grid on;xlabel('Elapsed time (s)');ylabel('Position difference (m)');
    set(findall(fig,'Type','axes'),'Color','white','XColor','black','YColor','black','GridColor',[.7,.7,.7]);
    set(findall(fig,'Type','text'),'Color','black');set(findall(fig,'Type','legend'),'Color','white','TextColor','black');
    exportgraphics(fig,fullfile(outputFolder,'trajectory.png'),BackgroundColor="white");close(fig);disp(metrics);
end

function ref=referencePoses(p)
    scale=cosd(p(1,1));radius=6378137;
    xy=[scale*radius*deg2rad(p(:,2)),scale*radius*log(tan(deg2rad(90+p(:,1))/2))];
    ref=[xy-xy(1,:),p(:,6),p(:,3)-p(1,3)];
end

function frame=asFrame(xyz)
    frame=struct('x',xyz(:,1),'y',xyz(:,2),'z',xyz(:,3));
end

function R=rotation(yaw)
    R=[cos(yaw),-sin(yaw);sin(yaw),cos(yaw)];
end

function [h,l,tilt]=motionInputs(sensors,initialTilt)
% Resolve planar motion at the OXTS origin.
    t=sensors.time;n=numel(t);tilt=zeros(n,2);tilt(1,:)=initialTilt;rate=zeros(n,1);acc=zeros(n,2);
    for k=1:n
        if k>1
            w=(sensors.bodyAngularRate(k-1,:)+sensors.bodyAngularRate(k,:))/2;phi=tilt(k-1,1);theta=tilt(k-1,2);
            derivative=[w(1)+tan(theta)*(sin(phi)*w(2)+cos(phi)*w(3)),cos(phi)*w(2)-sin(phi)*w(3)];
            tilt(k,:)=tilt(k-1,:)+(t(k)-t(k-1))*derivative;
        end
        phi=tilt(k,1);theta=tilt(k,2);w=sensors.bodyAngularRate(k,:);
        rate(k)=(sin(phi)*w(2)+cos(phi)*w(3))/cos(theta);
        a=kittiTiltRotation(phi,theta)*sensors.bodyAcceleration(k,:).';acc(k,:)=a(1:2).';
    end
    h=struct('time',t,'longitudinalSpeed',sensors.velocity(:,1),'bodyVelocityValid',isfinite(sensors.velocity), ...
        'longitudinalAcceleration',acc(:,1),'lateralAcceleration',acc(:,2),'yawRate',rate);
    l=struct('time',t,'lateralVelocity',sensors.velocity(:,2),'velocityValid',isfinite(sensors.velocity(:,2)), ...
        'yawRate',rate,'yawRateValid',isfinite(rate));
end

function [packet,model]=syntheticGnss(reference,time)
% Use the project simulation priors. The private stream leaves perception RNG untouched.
    sensors=mncavSensorConfig();
    model=struct('source',"OXTS reference plus simulated noise at each query epoch", ...
        'distribution',"independent zero-mean Gaussian per axis, heading and epoch", ...
        'positionStdPerAxisM',sensors.referenceGnssIns.positionErrorSimulationPriorM, ...
        'headingStdRad',sensors.referenceGnssIns.headingErrorSimulationPriorRad, ...
        'generator',"mt19937ar",'seed',20261201);
    stream=RandStream(char(model.generator),'Seed',model.seed);
    position=reference(:,1:2)+model.positionStdPerAxisM*randn(stream,numel(time),2);
    yaw=reference(:,3)+model.headingStdRad*randn(stream,numel(time),1);
    packet=struct('time',time,'valid',all(isfinite(reference),2),'delay',0, ...
        'position',position,'heading',atan2(sin(yaw),cos(yaw)), ...
        'headingStdRad',repmat(model.headingStdRad,numel(time),1));
end
