function report=runDowntownReferenceExperiment(datasetRoot,outputRoot,options)
% runDowntownReferenceExperiment Build and replay every prepared Downtown bag.
% Add YALMIP and SeDuMi first. Fresh nominal lateral gains are shared within
% this operation; saved historical gain snapshots are never live defaults.
    arguments
        datasetRoot (1,1) string="data/processed/downtown_reference_gnss_free_20261005"
        outputRoot (1,1) string=""
        options.Only (1,1) string=""
        options.MapRoot (1,1) string=""
    end
    setupVehicleLocalization();maxNumCompThreads(2);
    protocol=downtownReferenceReplayConfig();
    expectedTheta=[];
    if outputRoot == ""
        % The map builder and replay exchange files for the duration of this run.
        outputRoot = string(tempname);
        mkdir(outputRoot);
        removeScratch = onCleanup(@() rmdir(outputRoot,'s'));
    elseif ~isfolder(outputRoot)
        mkdir(outputRoot);
    end
    cfg=lateralObserverConfig();timer=tic;lateralDesign=designLateralObserverGains(cfg);synthesisSeconds=toc(timer);
    save(fullfile(outputRoot,'lateral_design.mat'),'lateralDesign','cfg','synthesisSeconds','-v7.3');
    folders=dir(fullfile(datasetRoot,'raw_data*'));records=cell(0,1);
    for k=1:numel(folders)
        name=string(folders(k).name);if strlength(options.Only)>0 && ~contains(name,options.Only),continue;end
        dataset=fullfile(datasetRoot,name);target=fullfile(outputRoot,name);mapFolder=fullfile(target,'map');localFolder=fullfile(target,'localization');
        if strlength(options.MapRoot)>0,mapFolder=fullfile(options.MapRoot,name,'map');end
        if ~isfile(fullfile(dataset,'metadata.json')),continue;end
        record=struct('sequence',name,'status',"started");
        try
            if ~isfile(fullfile(mapFolder,'map_summary.json'))
                assert(strlength(options.MapRoot)==0,'VehicleLocalization:MissingFrozenMap','The supplied frozen map is unavailable.');
                buildDowntownReferenceFeatureMap(dataset,mapFolder);
            else
                saved=jsondecode(fileread(fullfile(mapFolder,'map_summary.json')));
                assert(isfield(saved,'mapPerceptionVersion') && ...
                    string(saved.mapPerceptionVersion)==protocol.mapPerceptionVersion, ...
                    'VehicleLocalization:StaleFineMap', ...
                    'Rebuild the map with the current Downtown perception configuration.');
            end
            inputs=prepareDowntownMotionInputs(dataset,lateralDesign);[ids,native]=downtownReplayFrameSchedule(dataset,inputs);
            packet=readDowntownInitialPose(dataset,ids(1),native(1));
            if isfile(fullfile(localFolder,'summary.json'))
                summaryFile=fullfile(localFolder,'summary.json');
                existing=jsondecode(fileread(summaryFile));
                assert(~isfield(existing,'lidarScore') || string(existing.lidarScore)=="calibratedLog", ...
                    'VehicleLocalization:StaleLidarScore','The saved replay uses a retired LiDAR score. Choose a fresh output root.');
                mapFile=fullfile(mapFolder,'probability_cloud.mat');
                mapInfo=dir(mapFile); resultInfo=dir(summaryFile);
                assert(isfield(existing,'mapFile') && isscalar(mapInfo) && ...
                    isequal(java.io.File(existing.mapFile).getCanonicalPath(), ...
                        java.io.File(char(mapFile)).getCanonicalPath()) && ...
                    mapInfo.datenum<=resultInfo.datenum, ...
                    'VehicleLocalization:StaleReplayMap', ...
                    'The saved trajectory predates or uses a different map. Choose a fresh output folder.');
                expectedInputs=localizationSupport.invariantInputs(protocol.observer);
                assert(isfield(existing,'scaleSelection') && string(existing.scaleSelection)=="sdp" && ...
                    isfield(existing,'gainInputs') && isfield(existing.gainInputs,'theta') && ...
                    isscalar(existing.gainInputs.theta) && isfinite(existing.gainInputs.theta) && existing.gainInputs.theta>0, ...
                    'VehicleLocalization:StaleReplayConfiguration','Replay requires an automatically synthesized gain.');
                if isempty(expectedTheta)
                    [~,expectedTheta]=globalObserverHighGainRegion(protocol.observer);
                end
                assert(abs(existing.gainInputs.theta-expectedTheta)<=1e-6*expectedTheta, ...
                    'VehicleLocalization:StaleReplayConfiguration','Saved scale differs from the current gain solve.');
                % Compare the solved scale above with tolerance, and every other input exactly.
                expectedInputs.theta=existing.gainInputs.theta;
                expectedInputs=jsondecode(jsonencode(expectedInputs));
                assert(isfield(existing,'gainInputs') && isequaln(existing.gainInputs,expectedInputs), ...
                    'VehicleLocalization:StaleReplayConfiguration','The saved trajectory uses different global gain inputs. Choose a fresh output folder.');
                assert(isfield(existing,'observerArchitecture') && string(existing.observerArchitecture)==protocol.observer.kind && ...
                    isfield(existing,'replayVersion') && string(existing.replayVersion)==protocol.replayVersion, ...
                    'VehicleLocalization:StaleObserver','Existing output uses a different observer; choose a new output root.');
                assert(isfield(existing,'lidarChannel') && string(existing.lidarChannel)=="overlapGradient" && ...
                    isfield(existing,'initializationMode') && string(existing.initializationMode)=="reference_pose_once" && ...
                    existing.referenceInitializationCount==1 && ~existing.referenceUsedAfterInitialization && ...
                    norm(existing.initialPose(:)-packet.poseXYTheta(:))<1e-10, ...
                    'VehicleLocalization:StaleInitialization','Existing output uses a different initialization; choose a new output root.');
                validateDowntownInitialPose(existing.initialPosePacket,ids(1),native(1));
            else
                replayDowntownGnssFreeLocalization(dataset,fullfile(mapFolder,'probability_cloud.mat'),localFolder,lateralDesign,InitialPosePacket=packet);
            end
            record.metrics=scoreDowntownReferenceLocalization(dataset,localFolder);record.status="completed";
        catch exception
            record.status="failed";record.identifier=string(exception.identifier);record.error=string(exception.message);
            fprintf(2,'%s\n',getReport(exception,'extended','hyperlinks','off'));
        end
        records{end+1}=record; %#ok<AGROW>
        f=fopen(fullfile(outputRoot,'batch_status.json'),'w');fprintf(f,'%s\n',jsonencode(records,PrettyPrint=true));fclose(f);
    end
    passed=~isempty(records) && all(cellfun(@(r) r.status=="completed" && r.metrics.meetsRmseTargets,records));
    report=struct('records',{records},'lateralSynthesisSeconds',synthesisSeconds,'gnssAvailable',false, ...
        'allSelectedDrivesMeetRmseTargets',passed);
end
