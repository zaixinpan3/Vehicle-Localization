function [packet,anchor,trace]=annealQuery(packet,native,heat,prior,mobility,C,poseTarget,available,D)
% Evaluate candidate endpoints through the same implicit observer step.
    origin=packet.linearizationPose;
    [q,indices]=unique([origin,heat.seed].','rows','stable');
    q=q.';
    for sigma=heat.widths
        [m,evaluate]=heat.evaluate(sigma,q(:,1));
        for j=1:size(q,2)
            if j>1,m=evaluate(q(:,j));end
            q(:,j)=q(:,j)-pinv(m.gram)*m.gradient;
        end
    end
    % Coarse smoothing shifts the centroid of a partial view. Compare the
    % axis-based translations directly at native resolution.
    q=[q,heat.axisPoses];
    indices=[indices;2+(1:size(heat.axisPoses,2)).'];
    angle=q(3,:)-origin(3);
    q(3,:)=origin(3)+atan2(sin(angle),cos(angle));
    peak=native(q(:,1));source=indices(1);
    for j=2:size(q,2)
        p=native(q(:,j));
        if p.score>peak.score
            peak=p;source=indices(j);
        end
    end

    % Each endpoint uses its own line geometry. The local endpoint also
    % determines the precision used to measure the cost of a displacement.
    packet=observerInternal.profilePointOffsets(packet,mobility);
    peak=observerInternal.profilePointOffsets(peak,mobility);
    % The inverse Hessian of the local joint model gives the least work
    % needed for a prescribed displacement in the measured directions.
    compliance=mobility/(eye(3)+packet.gram*mobility);
    projected=D*compliance*D.';
    work=chol((projected+projected.')/2,'lower')\D;
    first=native(endpoint(packet));
    limit=residual(first.linearizationPose);
    best=first.score;cost=0;selected=0;
    candidates=[origin-C*prior,endpoint(peak)];
    labels=[5,source];
    for j=1:size(candidates,2)
        proposal=native(candidates(:,j));
        if ~proposal.available,continue;end
        proposal=observerInternal.profilePointOffsets(proposal,mobility);
        last=native(endpoint(proposal));
        delta=last.linearizationPose-first.linearizationPose;
        price=.5*norm(work*delta)^2;
        if last.score-price>best-cost && all(residual(last.linearizationPose)<=limit)
            best=last.score;cost=price;
            packet=proposal;
            selected=labels(j);
        end
    end
    % Only C*anchor enters the joint map equation.
    shift=packet.linearizationPose-origin;
    anchor=prior+C.'*((C*C.')\shift);
    trace=struct('widths',[Inf,heat.widths,0],'initialEndpointScore',first.score, ...
        'refinedEndpointScore',best,'motionWork',cost,'accepted',selected~=0, ...
        'seedIndex',selected,'initialEndpoint',first.linearizationPose,'query',packet.linearizationPose);

    function r=residual(pose)
        d=pose-poseTarget;
        r=[norm(d(1:2)),abs(atan2(sin(d(3)),cos(d(3))))];
        r=r(available);
    end

    function pose=endpoint(m)
        F=m.gram;
        force=(eye(3)+F*mobility)\(F*(m.linearizationPose-origin)-m.gradient);
        pose=origin+mobility*force;
    end
end
