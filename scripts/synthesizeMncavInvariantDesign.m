function [design,cfg]=synthesizeMncavInvariantDesign(cfg)
% Solve and verify temporary gains from this run's fully configured inputs.
% Returns the design and a ready-to-run configuration; reads/writes no gains
% file and always re-solves, including when cfg already contains a design.
% design.verification.multiSensor reports local continuous-time bounds.
% The common bound requires the configured pose floor. The full bound
% assumes LiDAR meets that floor alone and GNSS pose, velocity, acceleration
% and yaw rate are complete. The observer uses one metric in all cases.
% For zero initial global error the factor on the normalized input at a
% certified fraction alpha of the extra pose floor is
%   2 / sqrt(metricFloor*commonRate*(commonRate+2*alpha*(fullRate-commonRate))).
% Use alpha=0 whenever the motion packet is incomplete. These factors act
% on the combined process and measurement disturbance in scaled coordinates.
    arguments
        cfg (1,1) struct=mncavFullObserverConfig()
    end
    setupVehicleLocalization();
    [design,cfg]=localizationSupport.synthesize(cfg);
    cfg.invariantDesign=design;cfg.gainSource="fresh-lmi";
    fprintf('High-gain scale (%s): %.9g.\n',design.scaleSelection,design.inputs.theta);
    v=design.verification;s=v.directionalLoss.worstEigenvalue;
    a=v.multiSensor;
    fprintf('Common metric at %d rate endpoints with %d uniform and %d full-sensor LMIs.\n', ...
        v.vertices,v.matrixInequalities,a.matrixInequalities);
    fprintf('Uniform eigenvalue upper bounds for GNSS %.9g, LiDAR %.9g, both %.9g.\n', ...
        s.gnssOnly,s.lidarOnly,s.both);
    fprintf('Conditional energy decay bounds per second under switching %.9g, with sustained full sensing %.9g.\n', ...
        a.commonEnergyDecayPerSecond,a.fullEnergyDecayPerSecond);
end
