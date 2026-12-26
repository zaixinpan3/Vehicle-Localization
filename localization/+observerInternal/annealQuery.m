function [packet,anchor,trace]=annealQuery(packet,native,heat,prior,mobility,C,poseRows,D)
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
    motionWork=motionWorkFactor(packet.gram,mobility,poseRows,D);
    first=native(endpoint(packet));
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

    function pose=endpoint(m)
        F=m.gram;
        force=(eye(3)+F*mobility)\(F*(m.linearizationPose-origin)-m.gradient);
        pose=origin+mobility*force;
    end
end

function work=motionWorkFactor(F,mobility,poseRows,D)
% Minimize the map quadratic over the observed pose coordinates.
    I=eye(3);
    free=I(:,~poseRows);
    R=free-I(:,poseRows)*(pinv(F(poseRows,poseRows))*F(poseRows,~poseRows));
    remaining=free*(R.'*F*R)*free.';
    compliance=mobility/(I+remaining*mobility);
    % Half the squared norm gives the minimum work along the measured axes.
    projected=D*compliance*D.';
    work=chol((projected+projected.')/2,'lower')\D;
end
