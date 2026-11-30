function ids = locspMapKeyframes(poses,valid)
% Retain one mapping sweep per 12 m or 20 degrees of reference displacement.
    ids=zeros(nnz(valid),1);count=0;
    for k=find(valid).'
        if count==0
            take=true;
        else
            delta=poses(k,:)-poses(ids(count),:);
            take=hypot(delta(1),delta(2))>=12 || abs(atan2(sin(delta(3)),cos(delta(3))))>=deg2rad(20);
        end
        if take,count=count+1;ids(count)=k;end
    end
    ids=ids(1:count);
end
