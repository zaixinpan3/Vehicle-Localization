function model=profilePointOffsets(model,mobility)
% Eliminate point-landmark offsets in the normals supported by lines.
% The score still ranks poses. Only its local model for the implicit step
% changes, including the coupling of translations to the heading.
    names=[model.channels.name];
    lineIndices=find(names=="curb" | names=="facade");
    pointIndices=find(names=="pole");
    if isempty(pointIndices) || isempty(lineIndices),return;end

    % Scale the normal mobility by the supported excess precision ratio.
    % Isotropic lines and lines without map support allow no offset.
    U=zeros(3,numel(lineIndices));
    for j=1:numel(lineIndices)
        c=model.channels(lineIndices(j));
        if c.supportFraction==0,continue;end
        A=c.gram(1:2,1:2)/c.supportFraction;
        [basis,values]=eig(A,'vector');
        [strong,k]=max(values);weak=min(values);
        if weak<=0 || strong==weak,continue;end
        n=basis(:,k);
        contrast=c.coefficient*c.supportFraction*((strong-weak)/weak);
        U(1:2,j)=sqrt(contrast*(n.'*mobility(1:2,1:2)*n))*n;
    end
    if ~any(U,'all'),return;end

    % Profile the point quadratic at displacement d+U*w with penalty
    % ||w||^2/2. Write the Schur complement as a sum of PSD terms.
    for j=pointIndices
        F=model.channels(j).gram;
        B=F*U;
        K=B/(eye(size(U,2))+U.'*B);
        T=eye(3)-K*U.';
        H=T*F*T.'+K*K.';
        model.channels(j).gram=(H+H.')/2;
        model.channels(j).gradient=T*model.channels(j).gradient;
    end
    weights=[model.channels.coefficient];
    model.gradient=[model.channels.gradient]*weights.';
    model.gram=sum(cat(3,model.channels.gram).*reshape(weights,1,1,[]),3);
    model.minimumGramEigenvalue=min(eig(model.gram));
end
