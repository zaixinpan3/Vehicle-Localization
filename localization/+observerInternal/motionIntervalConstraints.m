function constraints=motionIntervalConstraints(constant,linear,quadratic)
% Exact PSD constraints on constant + x*linear + x^2*quadratic, |x| <= 1.
% Reflection changes the sign of the y chain and its heading auxiliaries.
    x=[1:3,7,9];
    y=[4:6,8,10];
    Rx=sdpvar(5,5,'symmetric');
    Ry=sdpvar(5,5,'symmetric');
    Lx=sdpvar(5,5,'full');
    Ly=(linear(x,y)-Lx).';
    even=[constant(x,x)-Rx,Lx;Lx.',quadratic(y,y)+Ry];
    odd=[constant(y,y)-Ry,Ly;Ly.',quadratic(x,x)+Rx];
    constraints=[Rx>=0,Ry>=0,even>=0,odd>=0];
end
