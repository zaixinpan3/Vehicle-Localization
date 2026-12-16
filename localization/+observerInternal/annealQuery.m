function [packet,anchor,trace]=annealQuery(packet,native,heat,prior,mobility,C,poseGain,mode)
% A partial view can displace class centroids. Transport the prediction,
% centroid fit and axis fit through one frozen Gaussian scale space.
    origin=packet.linearizationPose;
    [q,indices]=unique([origin,heat.seed,heat.axisSeed].','rows','stable');
    q=q.';
    for sigma=heat.widths
        [m,evaluate]=heat.evaluate(sigma,q(:,1));
        for j=1:size(q,2)
            if j>1,m=evaluate(q(:,j));end
            q(:,j)=q(:,j)-pinv(m.gram)*m.gradient;
        end
    end
    angle=q(3,:)-origin(3);
    q(3,:)=origin(3)+atan2(sin(angle),cos(angle));

    if mode~="endpoint"
        % All scores use the original crop. Only the candidate displacement
        % enters the projection. Keep the native Gram and the onboard anchor.
        anchor=prior;
        best=packet.score;candidate=origin;selected=0;
        for j=1:size(q,2)
            pose=q(:,j);
            if mode=="localSecant"
                pose=endpoint(native(pose));
                yaw=pose(3)-origin(3);
                pose(3)=origin(3)+atan2(sin(yaw),cos(yaw));
            end
            m=native(pose);
            if m.available && m.score>best
                best=m.score;candidate=pose;selected=indices(j);
            end
        end
        d=candidate-origin;
        gap=best-packet.score;
        predicted=-d.'*packet.gradient;
        correction=zeros(3,1);
        % Scores within roundoff are indistinguishable near alignment.
        if gap>eps(best) && gap>predicted && any(d)
            direction=poseGain\d;
            correction=((gap-predicted)/(d.'*direction))*direction;
            packet.secantCorrection=correction;
            packet.available=true;
        end
        trace=struct('widths',[Inf,heat.widths,0],'query',origin, ...
            'candidate',candidate,'seedIndex',selected,'scoreGain',gap, ...
            'predictedGain',predicted,'correction',correction,'accepted',any(correction));
        return
    end

    % Project each proposal through the implicit response before using it
    % as a query. This keeps each final linearization within O(dt) of origin.
    first=native(endpoint(packet));
    best=first.score;
    selected=0;
    for j=1:size(q,2)
        proposal=native(endpoint(native(q(:,j))));
        last=native(endpoint(proposal));
        if proposal.available && last.score>best
            best=last.score;
            packet=proposal;
            selected=indices(j);
        end
    end
    % Only C*anchor enters the joint map equation. Lift the winning query
    % without adding an artificial velocity or acceleration observation.
    shift=packet.linearizationPose-origin;
    anchor=prior+C.'*((C*C.')\shift);
    trace=struct('widths',[Inf,heat.widths,0],'initialEndpointScore',first.score, ...
        'refinedEndpointScore',best,'accepted',selected~=0,'seedIndex',selected, ...
        'query',packet.linearizationPose);

    function pose=endpoint(m)
        F=m.gram;
        force=(eye(3)+F*mobility)\(F*(m.linearizationPose-origin)-m.gradient);
        pose=origin+mobility*force;
    end
end
