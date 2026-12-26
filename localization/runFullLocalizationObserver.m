function estimate=runFullLocalizationObserver(data,cfg,options)
% runFullLocalizationObserver Run the current intrinsic global observer.
% Supply a feature map and scan clouds in data.lidarOverlap for LiDAR feedback.
% Heading prediction integrates the internal body yaw-rate state.
% All calls use the intrinsic eight-state design.
% The common-clock runtime uses the nominal fusion LMI gains.
% Pass this run's solved configuration to share gains within one experiment;
% if absent, the entry solves them before the first observer update.
% Supply aligned lateral estimates through LateralInputs; upstream synthesis is separate.
% Missing/invalid measurements withdraw their own correction for that frame.
% highRate.bodyVelocityValid selects signed body velocity (m/s).
% bodyAccelerationValid independently selects body-axis inertial acceleration
% (m/s^2) at the same output point. Each mask may select a whole pair per
% frame or its [longitudinal,lateral] components separately. An upstream
% velocity gap withdraws a group-gated pair or the explicitly gated lateral
% row. A missing highRate mask enables the pair subject to upstream validity.
% LateralInputs.yawRate is the upstream yaw-rate observation in rad/s. Its
% difference from the internal rate enters the first (linear) feedback term.
% A finite value is active when yawRateValid is true (defaults to true).
% During upstream-rate gaps, heading propagates with the internal rate.
% The common angular metric lets other available innovations update that rate.
% gnss.valid enables position feedback. Optional gnss.heading is in radians
% on that packet's clock; NaN means heading is unavailable. A separate
% data.gnssHeading stream can instead supply its own time, valid and delay=0.
% During receiver-heading gaps, signed wheel/lateral motion and yaw rate
% align a resolved antenna displacement between two available position fixes.
% The recovered angle uses the same angular gain and rotates the antenna
% offset. Until such a chord is available, position uses predicted yaw.
% cfg.gnss.positionStdM is the receiver position error scale in meters.
% diagnostics.recoveredHeading is NaN on frames without a derived angle.
% Optional LateralInputs.velocityValid gates the velocity-dependent innovations.
% Low-speed wheel/gyro packets enter through the same motion innovations.
% LiDAR remains available without velocity aiding, including at standstill.
% Scan mass fractions weight the calibrated class scores at every scale.
% Each Gaussian pair contributes its supported directional precision.
% diagnostics.lidarMatched{k}.poseAscent and diagnostics.poseGram contain
% the local ascent and precision after eliminating point offsets along
% supported curb and facade normals. The class diagnostics use this same model.
% Each scan uses a single coarse-to-fine Gaussian continuation. All scales
% share one prediction and one crop. The native score ranks the endpoints.
% InformationWindow > 0 (s) reports transported pose information and actual
% motion coverage on trailing windows. This diagnostic does not change the observer.
% Rank every supported proposal at its implicit endpoint. The joint GNSS
% residual in the onboard metric may not grow relative to the local endpoint.
% The switch cost retains onboard work along measured motion axes and
% the local map penalty on pose coordinates left unchecked by GNSS.
% diagnostics.lidarOverlap.annealing records scales, initialEndpoint,
% native endpoint scores, motionWork and the selected query.
% seedIndex 0 retains the onboard query. Indices 1 and 2 indicate the
% annealed prediction and centroid fit, 3 and 4 the two orientations of
% the covariance axis, and 5 the propagated pose before onboard correction.
% diagnostics.lidarIncrement is the physical state increment attributable to
% LiDAR at the joint solution, with one row per epoch.
    arguments
        data (1,1) struct
        cfg (1,1) struct=mncavFullObserverConfig()
        options.InformationWindow (1,1) double {mustBeReal,mustBeFinite,mustBeNonnegative}=0
        options.LateralInputs (1,1) struct=struct()
    end
    localizationSupport.rejectExternalLidar(data);
    valid=false(numel(data.highRate.time),1);
    lidar=struct('valid',valid,'name',"none");
    if isfield(data,'lidarOverlap')
        lidar=overlapSource(data.lidarOverlap,data.highRate.time(:));
        lidar.name="overlapGradient";
        map=lidar.map;sources=lidar.sources;settings=lidar.config;
        settings.alignedGeometry=options.InformationWindow>0;
        lidar.evaluate=@(k,pose)localizationSupport.evaluateOverlapGradient(map,sources{k},pose,settings);
    end
    estimate=observerInternal.integrate(data,cfg,options.LateralInputs,lidar,options.InformationWindow);
end

function o=overlapSource(o,t)
    n=numel(t);
    assert(isstruct(o) && isscalar(o) && all(isfield(o,{'map','sources'})) && iscell(o.sources) && ...
        numel(o.sources)==n && isfield(o.map,'components'),'VehicleLocalization:InvalidOverlapSource', ...
        'lidarOverlap requires a map cloud and one source-cloud cell per frame.');
    o.sources=o.sources(:);
    if ~isfield(o,'valid'),o.valid=~cellfun(@isempty,o.sources);end
    assert(numel(o.valid)==n && all(ismember(o.valid,[0,1])),'VehicleLocalization:InvalidOverlapSource', ...
        'lidarOverlap.valid must be one logical value per frame.');
    o.valid=logical(o.valid(:)) & ~cellfun(@isempty,o.sources);
    if isfield(o,'time')
        assert(isequal(o.time(:),t),'VehicleLocalization:SynchronousInputsRequired', ...
            'Overlap source clocks must equal the localization clock.');
    end
    if isfield(o,'delay')
        assert(isequal(o.delay,0),'VehicleLocalization:FullZeroDelayRequired', ...
            'Overlap sources require zero perception delay.');
    end
    if ~isfield(o,'config'),o.config=overlapGradientConfig();end
end
