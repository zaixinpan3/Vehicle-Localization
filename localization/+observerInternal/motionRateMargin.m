function [margin,rate]=motionRateMargin(base,linear,quadratic,p3,singleCredits)
% Minimum eigenvalue of the lifted motion LMI on the signed rate interval.
% x is the nonnegative rate divided by its bound. The returned margin is
% rounded down and rate is a physical-curve witness in normalized coordinates.
% singleCredits counts the active rank-one additions to the isotropic form.
    finish=base+linear+quadratic;
    endpoint=[min(eig(base)),min(eig(finish))];
    [upper,index]=min(endpoint);
    rate=index-1;
    scale=max(1,norm(base,'fro')+norm(linear,'fro')+norm(quadratic,'fro'));
    guard=64*eps(scale);
    margin=upper-guard;
    if singleCredits<2 || (~any(linear(:)) && ~any(quadratic(:)))
        return
    end

    n=p3/norm(p3);
    normal=[kron(eye(2),n);zeros(4,2)];
    complement=blkdiag(kron(eye(2),null(n.')),eye(4));
    pivot=complement.'*base*complement;
    cross=complement.'*[base*normal,linear*normal,quadratic*normal];
    constant=diag(normal.'*base*normal);
    squared=diag(normal.'*quadratic*normal);

    % Weyl's bound initializes the certified side of the bracket.
    margin=endpoint(1)-norm(linear,'fro')-norm(quadratic,'fro')-guard;
    trial=upper-2*guard;
    tolerance=max(4*guard,1e-10*max(1,abs(upper)));
    for iteration=1:64
        if upper-margin<=tolerance,break;end
        [factor,status]=chol((pivot+pivot.')/2-trial*eye(8),'lower');
        if status==0
            points=criticalRates(factor\cross,constant-trial,squared);
            eigenvalues=zeros(size(points));
            for j=1:numel(points)
                x=points(j);
                eigenvalues(j)=min(eig(base+x*linear+x^2*quadratic));
            end
            [observed,j]=min(eigenvalues);
            if observed<upper
                upper=observed;
                rate=points(j);
            end
            if observed>trial+guard
                margin=trial;
            end
        else
            % The constant principal block bounds every rate from above.
            upper=min(upper,min(eig((pivot+pivot.')/2))+guard);
        end
        trial=(margin+upper)/2;
    end
    margin=margin-guard;
end

function x=criticalRates(whitened,constant,squared)
% Ascending coefficients of the two concave diagonals and the odd cross term.
    V=whitened(:,1:2);
    W=whitened(:,3:4);
    Y=whitened(:,5:6);
    diagonal=[constant.'-sum(V.^2,1);squared.'-sum(W.^2+2*V.*Y,1);-sum(Y.^2,1)];
    cross=-[V(:,1).'*W(:,2)+W(:,1).'*V(:,2),Y(:,1).'*W(:,2)+W(:,1).'*Y(:,2)];
    scale=max(abs([diagonal(:);cross(:)]));
    if scale==0
        x=[0;1];
        return
    end
    diagonal=diagonal/scale;
    cross=cross/scale;
    determinant=conv(diagonal(:,1),diagonal(:,2)).'-[0,conv(cross,cross),0];
    derivative=(1:4).*determinant(2:5);
    x=sqrt(polynomialPartition(fliplr(derivative)));
end

function points=polynomialPartition(coefficients)
% Split at derivative roots before bracketing simple roots. Keeping the
% split points also checks multiple roots without a multiplicity tolerance.
    if numel(coefficients)<=1 || ~any(coefficients(1:end-1))
        points=[0;1];
        return
    end
    splits=polynomialPartition(polyder(coefficients));
    signs=sign(polyval(coefficients,splits));
    crossings=find(signs(1:end-1).*signs(2:end)<0);
    interior=zeros(size(crossings));
    for j=1:numel(crossings)
        i=crossings(j);
        interior(j)=fzero(@(u) polyval(coefficients,u),splits(i:i+1));
    end
    points=sort([splits;interior]);
end
