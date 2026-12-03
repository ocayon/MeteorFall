function WND = wind_data(DATA)
% Harness override of the thesis wind_data.m: identical except that each
% .mat file is loaded into a struct (S = load(...)). In MATLAB R2024b the
% name 'wind' resolves to a toolbox function, so the original
% load(...); x = wind; pattern fails.
    %% Initial calculations
    % Date [yyyymmdd]
    yyyy = sprintf('%d',DATA.year);
    if DATA.month <10
        mm = sprintf('0%d',DATA.month);
    else
        mm = sprintf('%d',DATA.month);
    end
    if DATA.day <10
        dd = sprintf('0%d',DATA.day);
    else
        dd = sprintf('%d',DATA.day);
    end
    date = [yyyy,mm,dd];
    % Day of the year from 1st January
    if DATA.month ~=1
        dayOfYear = DATA.day + sum(eomday(DATA.year,1:(DATA.month-1)));
    else
        dayOfYear = DATA.day;
    end
    % Starting time [s]
    t0 = DATA.hour*3600+DATA.minute*60+DATA.second;


    %% Mesh definition
    % Pressure grid for wind data [Pa]

    t_wind_steps = [0,6,12,18]*3600;
    % Time steps
    t_first = max(t_wind_steps((t_wind_steps<=t0)==1));
    t_second = min(t_wind_steps((t_wind_steps>=t0)==1));
    %% Wind data
    if t_first == t_wind_steps(1)
        if exist(['wind_data/wind_',date,'_','0000','.mat'], 'file') == 2
            S = load(['wind_data/wind_',date,'_','0000','.mat']);
            wind_dat{1} = S.wind;
        end
        if exist(['wind_data/wind_',date,'_','0600','.mat'], 'file') == 2
            S = load(['wind_data/wind_',date,'_','0600','.mat']);
            wind_dat{2} = S.wind;
        end
    elseif t_first == t_wind_steps(2)
        if exist(['wind_data/wind_',date,'_','0600','.mat'], 'file') == 2
            S = load(['wind_data/wind_',date,'_','0600','.mat']);
            wind_dat{1} = S.wind06;
        end 
        if exist(['wind_data/wind_',date,'_','1200','.mat'], 'file') == 2
            S = load(['wind_data/wind_',date,'_','1200','.mat']);
            wind_dat{2} = S.wind06;
        end
    elseif t_first == t_wind_steps(3)
        if exist(['wind_data/wind_',date,'_','1200','.mat'], 'file') == 2
            S = load(['wind_data/wind_',date,'_','1200','.mat']);
            wind_dat{1} = S.wind06;
        end 
        if exist(['wind_data/wind_',date,'_','1800','.mat'], 'file') == 2
            S = load(['wind_data/wind_',date,'_','1800','.mat']);
            wind_dat{2} = S.wind06;
        end
    elseif t_first == t_wind_steps(4)
        if exist(['wind_data/wind_',date,'_','1800','.mat'], 'file') == 2
            S = load(['wind_data/wind_',date,'_','1800','.mat']);
            wind_dat{1} = S.wind;
        end 
        if exist(['wind_data/wind_',date,'_','0000','.mat'], 'file') == 2
            S = load(['wind_data/wind_',date,'_','0000','.mat']);
            wind_dat{2} = S.wind;
        end
    end
    %% Wind velocity interpolation [m/s]
    
    if DATA.LON2 < 0
        lon_0 = 360+DATA.LON2;
    else
        lon_0 = DATA.LON2;
    end
    
    lat_0 = DATA.LAT2;
    
    lon_pos = 2*round(lon_0)+1;
    lat_pos = -2*round(lat_0)+181;

    WND.wind_u1 = wind_dat{1}.wind_u((lat_pos-8):(lat_pos+8),(lon_pos-8):(lon_pos+8),:);
    WND.wind_u2 = wind_dat{2}.wind_u((lat_pos-8):(lat_pos+8),(lon_pos-8):(lon_pos+8),:);
    WND.wind_v1 = wind_dat{1}.wind_v((lat_pos-8):(lat_pos+8),(lon_pos-8):(lon_pos+8),:);
    WND.wind_v2 = wind_dat{2}.wind_v((lat_pos-8):(lat_pos+8),(lon_pos-8):(lon_pos+8),:);
    WND.wind_vert1 = wind_dat{1}.wind_vert((lat_pos-8):(lat_pos+8),(lon_pos-8):(lon_pos+8),:);
    WND.wind_vert2 = wind_dat{2}.wind_vert((lat_pos-8):(lat_pos+8),(lon_pos-8):(lon_pos+8),:);

    WND.lon_val = wind_dat{1}.nlon((lon_pos-8):(lon_pos+8));
    WND.lat_val = wind_dat{1}.nlat((lat_pos-8):(lat_pos+8));
    WND.p_val = wind_dat{1}.p;
    WND.pvert_val = wind_dat{1}.p_vert;

    WND.t_first = t_first;
    WND.t_second = t_second;
    WND.t_0 = t0;

end

