function [te,ye]=propagate1(ts,ys,DATA,WND,id)
% Harness override of the thesis propagate1.m: same integration call, but
% the per-fragment figures are replaced by a log of every integration in
% the global REF_LOG (start/end state, number of steps and, if
% REF_KEEP_TRAJ is true, the full time history).

global REF_LOG REF_KEEP_TRAJ

[t,y] = ode45(@(t,Y) odefcn(t,Y,DATA,WND) , [ts,ts+1000] , ys, ...
    odeset('RelTol', 1e-8,'AbsTol', 1e-8,'events',@(t,y) yequals0(t,y,DATA,id)));

te = t(end);
ye = y(end,:);

k = numel(REF_LOG) + 1;
REF_LOG(k).id = id;
REF_LOG(k).ts = ts;
REF_LOG(k).ys = ys;
REF_LOG(k).te = te;
REF_LOG(k).ye = ye;
REF_LOG(k).nsteps = numel(t);
if ~isempty(REF_KEEP_TRAJ) && REF_KEEP_TRAJ
    REF_LOG(k).t = t;
    REF_LOG(k).y = y;
end
end
