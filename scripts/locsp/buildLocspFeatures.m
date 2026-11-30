function buildLocspFeatures(folder,shard,shards)
% Process every recorded scan. Use an empty scratch folder for a new calibration.
    arguments
        folder (1,1) string
        shard (1,1) double {mustBeInteger,mustBePositive}=1
        shards (1,1) double {mustBeInteger,mustBePositive}=1
    end
    d=load(fullfile(folder,"prepared.mat"));[poses,valid]=locspReference(d);
    isKey=false(size(valid));isKey(locspMapKeyframes(poses,valid))=true;
    work=fullfile(folder,"features");if ~isfolder(work),mkdir(work);end
    online=perceptionConfig("locsp");offline=perceptionConfig("locsp","offline");
    starts=1:32:size(d.scans,1);indices=find(~isfile(fullfile(work,compose("block_%06d.mat",starts))));
    assert(shard<=shards);indices=indices(mod(indices-1,shards)==shard-1);
    fprintf('%s: %d scans, %d map keyframes, %d feature blocks outstanding.\n',folder,numel(valid),nnz(isKey),numel(indices));
    scans=d.scans;
    for b=1:numel(indices)
        first=starts(indices(b));ids=first:min(first+31,size(scans,1));
        makeBlock(folder,work,scans(ids,:),poses(ids,:),isKey(ids),first,online,offline);
    end
end

function makeBlock(folder,work,scans,pose,isKey,first,online,offline)
    f=fopen(fullfile(folder,"leveled.xyz"),'rb','ieee-le');
    assert(f>=0,'LOCSP:Cloud','Missing leveled cloud.');clean=onCleanup(@()fclose(f));
    names=offline.featureNames;sources=cell(size(scans,1),1);points=cell(numel(names),size(scans,1));
    rng(first,'twister');
    for k=1:size(scans,1)
        assert(fseek(f,scans(k,2)*12,'bof')==0);
        xyz=fread(f,[3,scans(k,3)],'single=>double').';assert(size(xyz,1)==scans(k,3));
        frame=struct('x',xyz(:,1),'y',xyz(:,2),'z',xyz(:,3));
        cloud=perceiveCoarseProbabilityCloud(frame,online);
        sources{k}=localizationSupport.projectSemanticProbabilityCloud(cloud,2);
        if isKey(k)
            m=perceiveFrame(frame,offline);
            c=cos(pose(k,3));s=sin(pose(k,3));
            for i=1:numel(names)
                v=xyz(logical(m.featureMasks.(names(i))),:);
                v(:,1:2)=v(:,1:2)*[c,s;-s,c]+pose(k,1:2);v(:,3)=v(:,3)+pose(k,4);
                [~,keep]=unique(floor(v(:,1:2)/.25),'rows','stable');points{i,k}=v(keep,:);
            end
        end
    end
    filename=fullfile(work,compose("block_%06d.mat",first));
    tmp=filename+".tmp.mat";save(tmp,"sources","points","isKey","-v7");movefile(tmp,filename);
end
