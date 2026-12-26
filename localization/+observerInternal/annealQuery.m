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

    packet=observerInternal.profilePointOffsets(packet,mobility);
    checked=logical(available([1 1 2]));
    I=eye(3);
    poseWork=workFactor(mobility,I(checked,:));
    motionWork=workFactor(localCompliance(packet.gram,mobility,checked),D);
    first=native(endpoint(packet));
    limit=residual(first.linearizationPose);
    best=first.score;cost=0;selected=0;
    % The propagated pose is already a query. Each registration seed
    % supplies its own query before we rank the resulting endpoints.
    candidates=[origin-C*prior,q];
    labels=[5;indices];
    for j=1:size(candidates,2)
        query=candidates(:,j);
        if j>1
            seed=native(query);
            if ~seed.available,continue;end
            query=endpoint(observerInternal.profilePointOffsets(seed,mobility));
        end
        if isequal(query,origin),continue;end
        proposal=native(query);
        if ~proposal.available,continue;end
        proposal=observerInternal.profilePointOffsets(proposal,mobility);
        pose=endpoint(proposal);
        if ~(residual(pose)<=limit),continue;end
        price=.5*norm(motionWork*(pose-first.linearizationPose))^2;
        last=native(pose);
        if last.score-price>best-cost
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
        d(3)=atan2(sin(d(3)),cos(d(3)));
        d(~checked)=0;
        r=norm(poseWork*d);
    end

    function pose=endpoint(m)
        F=m.gram;
        force=(eye(3)+F*mobility)\(F*(m.linearizationPose-origin)-m.gradient);
        pose=origin+mobility*force;
    end
end

function compliance=localCompliance(F,mobility,checked)
% Minimize the local map penalty over pose components already checked
% against GNSS. Keep the onboard work in every measured motion direction.
    I=eye(3);
    % Complete each unchecked axis by its least-cost displacement in F.
    unchecked=I(:,~checked);
    R=unchecked-I(:,checked)*(pinv(F(checked,checked))*F(checked,~checked));
    remaining=unchecked*(R.'*F*R)*unchecked.';
    compliance=mobility/(I+remaining*mobility);
end

function work=workFactor(compliance,D)
% Half the squared norm gives the least work for a prescribed projection.
    projected=D*compliance*D.';
    work=chol((projected+projected.')/2,'lower')\D;
end
