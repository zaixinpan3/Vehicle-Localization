function result=poseInformationWindows(time,position,information,coverage,seconds)
% Trailing integral of U' B U from left-held pose information and position.
% coverage selects body vx, vy and yaw-rate rows. Durations are in seconds.
% A sampled trajectory is a diagnostic, never a uniform observability proof.
    arguments
        time (:,1) double {mustBeReal,mustBeFinite}
        position (:,2) double {mustBeReal,mustBeFinite}
        information (3,3,:) double {mustBeReal,mustBeFinite}
        coverage (:,3) logical
        seconds (1,1) double {mustBeReal,mustBeFinite,mustBePositive}
    end
    n=numel(time);
    assert(n>1 && all(diff(time)>0) && size(position,1)==n && ...
        size(information,3)==n && size(coverage,1)==n, ...
        'VehicleLocalization:InformationWindow','Supply aligned observations on an increasing clock.');
    gram=nan(3,3,n);duration=nan(n,3);minimum=nan(n,1);first=1;
    for k=2:n
        start=time(k)-seconds;
        if start<time(1),continue;end
        while first<k-1 && time(first+1)<=start,first=first+1;end
        j=first:k-1;
        dt=diff([start;time(first+1:k)]);
        delta=position(j,:)-position(first,:);
        U=repmat(eye(3),1,1,numel(j));
        U(1:2,3,:)=reshape([-delta(:,2),delta(:,1)].',2,1,[]);
        terms=pagemtimes(pagemtimes(U,'transpose',information(:,:,j),'none'),U);
        W=sum(terms.*reshape(dt,1,1,[]),3);
        gram(:,:,k)=(W+W.')/2;
        minimum(k)=min(eig(gram(:,:,k)));
        duration(k,:)=dt.'*double(coverage(j,:));
    end
    result=struct('seconds',seconds,'gram',gram,'minimumEigenvalue',minimum, ...
        'bodyCoverageSeconds',duration,'uniformBoundVerified',false);
end
