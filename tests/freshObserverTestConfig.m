function cfg=freshObserverTestConfig(cfg)
% Return this run's temporary design, solving changed inputs before use.
% Only the shared test fixture owns this in-memory map; no file or persistent
% variable supplies gains, and teardown discards all designs between runs.
    arguments
        cfg (1,1) struct=mncavFullObserverConfig()
    end
    name='VehicleLocalizationFreshTestGains';
    assert(isappdata(0,name),'VehicleLocalization:TestGainScope', ...
        'Use freshObserverGainsFixture before requesting test gains.');
    designs=getappdata(0,name);
    key=jsonencode(localizationSupport.invariantInputs(cfg));
    if ~isKey(designs,key)
        [design,~]=synthesizeMncavInvariantDesign(cfg);designs(key)=design;
    end
    cfg.invariantDesign=designs(key);cfg.invariantObserver.theta=cfg.invariantDesign.inputs.theta;cfg.gainSource="fresh-lmi";
end
