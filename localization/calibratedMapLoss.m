function [loss,componentLoss]=calibratedMapLoss(classes,radius,fieldSecondMoment,excess)
% Uniform curvature loss for a prepared scan and a proposed pose radius.
% Each class supplies mapMass and scanMass before normalization, column
% vectors weight, selfSupport, supportHessianBound, and a scalar upper
% bound scoreHessianBound for the ideal class score Hessian norm.
% fieldSecondMoment bounds the aligned weighted sum of L2_c^2/Z_c.
% Take a supremum across admissible preparations
% before setting mapCurvatureLoss. The function never infers field bounds.
    arguments
        classes struct
        radius (1,1) double {mustBeReal,mustBePositive,mustBeFinite}
        fieldSecondMoment (1,1) double {mustBeReal,mustBeNonnegative,mustBeFinite}
        excess (1,1) double {mustBeReal,mustBeNonnegative,mustBeFinite}=0
    end
    componentLoss=cell(size(classes));
    if isempty(classes),loss=0;return;end
    count=numel(classes);
    mass=zeros(count,2);L=zeros(count,1);ideal=zeros(count,1);residual=zeros(count,1);
    for k=1:numel(classes)
        w=classes(k).weight;S=classes(k).selfSupport;H=classes(k).supportHessianBound;
        validateattributes(w,{'double'},{'column','real','finite','nonnegative','nonempty'});
        validateattributes(S,{'double'},{'size',size(w),'real','finite','nonnegative'});
        validateattributes(H,{'double'},{'size',size(w),'real','finite','nonnegative'});
        assert(abs(sum(w)-1)<1e-10,'VehicleLocalization:ClassWeights','Normalize each class.');
        A=1+S;e=H*(radius^2/2);
        x=min(S,e./(1+sqrt(max(0,1-e./A))));
        % Rationalized roots keep small displacements accurate.
        m=max((e./(sqrt(A+e)+sqrt(A))).^2,x.*(e-x)./(1+(S-x)));
        componentLoss{k}=m;
        Z=1+w.'*S;
        ideal(k)=w.'*(A.*log1p(S))/Z;
        residual(k)=w.'*m/Z;
        mass(k,:)=[classes(k).mapMass,classes(k).scanMass];
        L(k)=classes(k).scoreHessianBound;
    end
    validateattributes(mass,{'double'},{'real','finite','positive'});
    validateattributes(L,{'double'},{'real','finite','nonnegative'});
    validateattributes(ideal,{'double'},{'positive','finite'});
    slope=observerInternal.sharedClassSupport(mass)./ideal;
    weights=slope/sum(slope);
    % Each other factor can decrease the gradient coefficient quadratically.
    other=(ones(count)-eye(count))*(slope.*L);
    crossLoss=(weights.*L).'*other;
    loss=max(0,(fieldSecondMoment/3+crossLoss)*radius^2+2*(weights.'*residual)/radius^2-2*excess);
end
