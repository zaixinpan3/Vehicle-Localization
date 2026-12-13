function [region,theta]=globalObserverHighGainRegion(cfg)
% Uniform base-gain boundary and optional strictly feasible operating scale.
% Request a second output to also select a strictly feasible operating gain.
    arguments
        cfg (1,1) struct=mncavFullObserverConfig()
    end
    [region,theta]=observerInternal.regionalGain(cfg,true,nargout>1);
    region.analytical=analyticalObserverDesign(cfg);
end
