function P=advanceMetric(P,design,state,bodyRows,poseInfo,dt,discount,cfg)
% Frozen-coefficient midpoint quadrature of the discounted information ODE.
% Use only the previous epoch. Congruences preserve positive definiteness.
    [A,H,C]=localizationSupport.secants(state,state,cfg);
    if abs(state(8))>=cfg.maximumBodyYawRate
        r=sign(state(8))*cfg.maximumBodyYawRate;
        A([3,6],[2,5])=r^2*eye(2);
        A([3,6],[3,6])=2*r*[0,-1;1,0];
        A([3,6],8)=0;
    end
    H(5,8)=1;
    theta=design.theta;T=design.toPhysical;
    weights=theta.^[-3;-3;-5;-5;-3].*double(bodyRows(:));
    Q=C.'*poseInfo*C+H.'*(weights.*H);
    G=theta*(T\P/T);
    F=expm(-dt/2*(A+discount*eye(8)));
    next=F.'*(F.'*G*F+dt*Q)*F;
    P=T*next*T/theta;
    P=(P+P.')/2;
    [~,status]=chol(P);
    assert(status==0 && all(isfinite(P),'all') && rcond(P)>eps, ...
        'VehicleLocalization:MetricCondition','Discounted metric lost numerical rank. Check window coverage and discount.');
end
