function [END,n_f] = propagate_all(ts,ys,id,DATA,END,WND,n_f)
% Harness override of the thesis propagate_all.m (final version, Jan 2020),
% unchanged except for the choice of fragmentation routine:
%   DATA.frag_variant = 'two' (default) -> fragmentationevent.m, the
%       2-fragment model of thesis Sec. 4.9 used for the baseline results
%       (results/no_sens, Dec 2019 - Jan 2020);
%   DATA.frag_variant = 'mf' -> fragmentationeventmf.m with n_frag = 2,
%       which is what the final propagate_all.m calls.

[te,ye]=propagate1(ts,ys,DATA,WND,id);

VM_e = sqrt(ye(4)^2+ye(5)^2+ye(6)^2);
lla_e = ecef2lla([ye(1) ye(2) ye(3)]);

if DATA.atm == 1
    [~,~,~, rhoi] = atmoscoesa(lla_e(3));
elseif DATA.atm == 2
    [~, rhoi] = atmosnrlmsise00(lla_e(3),lla_e(1),lla_e(2),DATA.year,DATA.dayofyear,DATA.utsec);
    rhoi = rhoi(6);
end

P = (ye(4)^2+ye(5)^2+ye(6)^2)*rhoi;
P_f = DATA.(matlab.lang.makeValidName(['P_s' id])) - P;

if abs(P_f)<1e-3
    n_f = n_f +1;
    n_frag = 2;
    if isfield(DATA,'frag_variant') && strcmp(DATA.frag_variant,'mf')
        [ts,ys,DATA] = fragmentationeventmf(te,ye,DATA,VM_e,id,n_frag);
    else
        [ts,ys,DATA] = fragmentationevent(te,ye,DATA,VM_e,id);
    end
    for i=1:n_frag
        [END,n_f] = propagate_all(ts,ys(i,:),strcat(id,num2str(i)),DATA,END,WND,n_f);
    end
elseif lla_e(3)<261
    END.latf = [END.latf lla_e(1)];
    END.lonf = [END.lonf lla_e(2)];
    END.mf = [END.mf ye(7)];
    END.v_e = [END.v_e VM_e];
    END.t_end = [END.t_end te];
end
end
