function [packet,anchor,trace]=annealQuery(packet,native,heat,prior,mobility,C)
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
