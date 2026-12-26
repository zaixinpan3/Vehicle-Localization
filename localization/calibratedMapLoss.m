function [loss,componentLoss]=calibratedMapLoss(classes,radius,fieldSecondMoment,excess)
% Uniform curvature loss for a prepared scan and a proposed pose radius.
% Each class supplies its scanMass before normalization, normalized weight,
% selfSupport and supportHessianBound in its fixed density unit.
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
    mass=zeros(count,1);residual=zeros(count,1);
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
        residual(k)=w.'*m/Z;
        mass(k)=classes(k).scanMass;
    end
    validateattributes(mass,{'double'},{'real','finite','positive'});
    weights=mass/sum(mass);
    loss=max(0,fieldSecondMoment*radius^2/3+2*(weights.'*residual)/radius^2-2*excess);
end
