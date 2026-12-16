function cfg=mncavFullObserverConfig(options)
% MnCAV intrinsic prediction with direct linear upstream yaw-rate feedback.
% Body-rate translation has polynomial drift, including at zero speed.
% This factory returns parameters only. Solve gains immediately before use
% with [design,cfg]=synthesizeMncavInvariantDesign(cfg).
    arguments
        options.DesignOverride (1,1) struct=struct()
        options.Theta (1,1) double {mustBeReal,mustBeFinite,mustBePositive}
    end
    here=fileparts(mfilename('fullpath'));
    cfg=struct('kind',"mncav-annealed-calibrated-log-joint-implicit-v19",'maximumBodyYawRate',.4,'initialState',[]);
    % Select the LiDAR rule once per run. All modes share the same gains.
    cfg.lidarAnnealing="endpoint";
    cfg.synchronization=struct('gnssMaximumBracket',.15,'motionMaximumBracket',.025);
    receiver=jsondecode(fileread(fullfile(here,'mncavGnssHeading.json')));
    cfg.gnss=struct('positionStdM',receiver.positionErrorScaleM,'headingErrorScaleRad',receiver.headingErrorScaleRad, ...
        'outputPoint',jsondecode(fileread(fullfile(here,'mncavBestposOutputPoint.json'))));
    cfg.iss=struct('maximumSpeed',15,'maximumAcceleration',2, ...
        'minimumPositionStrength',.25,'minimumHeadingStrength',.97);
    % Regional design assumptions. The map loss must be supported by the scan
    % geometry for a local ISS claim. Set both losses' inputs to zero to
    % reproduce the nominal synthesis used for the original replay results.
    theta=[];
    if isfield(options,'Theta'),theta=options.Theta;end
    % The regional metric is deployed. The spectralCeiling objective jointly
    % designs the metric and motion credits at the same solved scale.
    z=struct('theta',theta,'lambda',.05,'margin',1e-7,'solver',"sedumi", ...
        'mapCurvatureLoss',.03,'headingRadiusRad',.10,'allowPartialPlanarBlocks',true, ...
        'metricObjective',"regional");
    assert(all(ismember(fieldnames(options.DesignOverride),fieldnames(z))), ...
        'VehicleLocalization:UnknownDesignOption','Unknown global observer design option.');
    for name=string(fieldnames(options.DesignOverride)).',z.(name)=options.DesignOverride.(name);end
    cfg.invariantObserver=z;cfg.gainSource="unsolved-invariant";
end
