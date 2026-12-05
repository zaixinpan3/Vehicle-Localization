function [design,cfg]=synthesizeMncavInvariantDesign(cfg)
% Solve and verify temporary gains from this run's fully configured inputs.
% Returns the design and a ready-to-run configuration; reads/writes no gains
% file and always re-solves, including when cfg already contains a design.
    arguments
        cfg (1,1) struct=mncavFullObserverConfig()
    end
    setupVehicleLocalization();
    [design,cfg]=localizationSupport.synthesize(cfg);
    cfg.invariantDesign=design;cfg.gainSource="fresh-lmi";
    fprintf('High-gain scale (%s): %.9g.\n',design.scaleSelection,design.inputs.theta);
    v=design.verification;s=v.directionalLoss.worstEigenvalue;
    fprintf('Common metric, %d scaled-rate endpoints, %d translation LMIs. Loss-adjusted eigenvalue upper bounds: GNSS %.9g, LiDAR %.9g, both %.9g.\n', ...
        v.vertices,v.matrixInequalities,s.gnssOnly,s.lidarOnly,s.both);
    if isfield(design,'metricOptimization')
        joint=design.metricOptimization;
        fprintf('Joint metric accepted: %d. Verified spectral ceiling %.9g (regional %.9g); solver status %d.\n', ...
            joint.accepted,v.maximumEigenvalueP,joint.referenceSpectralCeiling,joint.solverCode);
    end
    if isfield(v,'motionDissipation')
        motion=v.motionDissipation;
        fprintf('Fixed-gain motion margin across %d masks: %.9g (all five rows: %.9g).\n', ...
            size(motion.masks,1),motion.commonMargin,motion.margin(all(motion.masks,2)));
    end
end
