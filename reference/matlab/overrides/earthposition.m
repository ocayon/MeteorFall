function [yh,vh] = earthposition(date)
% Harness override of the thesis earthposition.m (Manel Soria, July 2019).
% Identical except that the SPICE root is taken from the environment
% variable MICE_HOME (default D:\TFG\Spice\mice) instead of a hard-coded
% path on the original laptop.

HOMESPICE = getenv('MICE_HOME');
if isempty(HOMESPICE)
    HOMESPICE = 'D:\TFG\Spice\mice';
end

METAKR={'https://naif.jpl.nasa.gov/pub/naif/generic_kernels/lsk/naif0012.tls','naif0012.tls', ...
        'https://naif.jpl.nasa.gov/pub/naif/generic_kernels/spk/planets/de430.bsp','de430.bsp' , ...
        'https://naif.jpl.nasa.gov/pub/naif/generic_kernels/pck/de-403-masses.tpc','de-403-masses.tpc', ...
        'https://naif.jpl.nasa.gov/pub/naif/generic_kernels/pck/moon_pa_de403_1950-2198.bpc','moon_pa_de403_1950-2198.bpc', ...
        'https://naif.jpl.nasa.gov/pub/naif/generic_kernels/pck/pck00010.tpc','pck00010.tpc', ...
        'https://naif.jpl.nasa.gov/pub/naif/generic_kernels/pck/Gravity.tpc','Gravity.tpc' };

initSPICEv(HOMESPICE,METAKR);

et0 = cspice_str2et(date);
[dearth,~] = cspice_spkezr('399',et0,'ECLIPJ2000','NONE','0'); % Earth w.r.t. SSB

yh = dearth(1:3);
vh = dearth(4:6);
end
