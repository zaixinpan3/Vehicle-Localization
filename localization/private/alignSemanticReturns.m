function [points,inputCount] = alignSemanticReturns(history,cfg)
% Transform each measured point directly from its own leveled frame. A yaw
% error rotates its range vector about the acquisition's vehicle origin.
    scans = [history.scans{:}];
    pose = history.motion;
    count = numel(scans);
    frame = repelem((1:count).',arrayfun(@(s) size(s.xyz,1),scans).');
    frame = frame(:);
    xyz = double(vertcat(scans.xyz));
    labels = double(vertcat(scans.semanticId));
    probability = double(vertcat(scans.probability));
    inputCount = size(xyz,1);

    yaw = pose(end,3);
    origin = (pose(:,1:2)-pose(end,1:2))*[cos(yaw),-sin(yaw);sin(yaw),cos(yaw)];
    c = cos(pose(:,3)-yaw);
    s = sin(pose(:,3)-yaw);
    r = [c(frame).*xyz(:,1)-s(frame).*xyz(:,2),s(frame).*xyz(:,1)+c(frame).*xyz(:,2)];
    xyz(:,1:2) = r+origin(frame,:);
    grid = scans(end).grid;
    inside = xyz(:,1)>=grid.xMin & xyz(:,1)<grid.xMax & xyz(:,2)>=grid.yMin & xyz(:,2)<grid.yMax;
    xyz = xyz(inside,:);
    r = r(inside,:);
    frame = frame(inside,:);
    labels = labels(inside,:);
    probability = probability(inside,:);

    % Q = u*I + v*(J*r)*(J*r)'. Its eigenvalues give the expected
    % Gaussian attenuation det(I + Q/h^2)^(-1/2) without a factorization.
    age = history.time(end)-history.time(frame);
    u = age*cfg.translationStdMPerSqrtSecond^2;
    v = age*cfg.yawStdRadPerSqrtSecond^2;
    q = [u+v.*r(:,2).^2,-v.*r(:,1).*r(:,2),u+v.*r(:,1).^2];
    support = ones(size(frame));
    if history.segment>0
        h2 = cfg.supportPitchM^2;
        reliability = 1./sqrt((1+u/h2).*(1+(u+v.*sum(r.^2,2))/h2));
        votes = otherScanSupport(xyz(:,1:2)/cfg.supportPitchM,labels,frame,reliability,count);
        support = reliability.*votes/(cfg.maximumFrames-1);
    end
    keep = support>0;
    points = struct('xyz',xyz(keep,:),'semanticId',labels(keep,:),'probability',probability(keep,:), ...
        'frame',frame(keep,:),'motionScatter',q(keep,:),'support',support(keep,:),'currentFrame',count);
end

function votes = otherScanSupport(xy,labels,frame,reliability,count)
% Bilinear footprints have unit mass. A scan paints the maximum at each
% class/node. Histogram intersection with that scan is then at most one,
% even for a densely sampled surface. Only occupied nodes need storage.
    n = size(xy,1);
    votes = zeros(n,1);
    if n==0 || count<2, return; end
    base = floor(xy);
    d = xy-base;
    phi = [(1-d(:,1)).*(1-d(:,2)),d(:,1).*(1-d(:,2)), ...
        (1-d(:,1)).*d(:,2),d(:,1).*d(:,2)];
    stride = max(base,[],1)-min(base,[],1)+2;
    base = base-min(base,[],1);
    key = base(:,1)+stride(1)*(base(:,2)+stride(2)*(labels-1));
    [nodes,~,idx] = unique(key+[0,1,stride(1),stride(1)+1]);
    idx = reshape(idx,n,4);
    footprints = reliability.*phi;
    for f = 1:count
        same = frame==f;
        ids = idx(same,:);
        values = footprints(same,:);
        field = accumarray(ids(:),values(:),[numel(nodes),1],@max,0);
        overlap = sum(min(phi,reshape(field(idx),n,4)),2);
        votes(~same) = votes(~same)+overlap(~same);
    end
end
