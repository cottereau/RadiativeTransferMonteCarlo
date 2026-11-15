function [I, names, iwName] = interfaceOf(kind, media)
%INTERFACEOF  lamb.Interface of a case, its body-channel names and its interface-wave name.
%   kind  'free' | 'solid-fluid' | 'solid-solid';  media.rho1/vp1/vs1 (lower solid, z > 0),
%   media.rho2/vp2[/vs2] (upper medium, z < 0)
m1 = lamb.Medium(media.rho1, media.vp1, media.vs1);
switch kind
    case 'free',        I = lamb.Interface(m1);  names = {'P1','SV1','SH1'};  iwName = 'Rayleigh';
    case 'solid-fluid', I = lamb.Interface(m1, lamb.Medium(media.rho2, media.vp2));
                        names = {'P1','SV1','SH1','Pf'};  iwName = 'Scholte';
    case 'solid-solid', I = lamb.Interface(m1, lamb.Medium(media.rho2, media.vp2, media.vs2));
                        names = {'P1','SV1','SH1','P2','SV2','SH2'};  iwName = 'Stoneley';
    otherwise, error('interfaceOf:kind', 'Unknown interface kind "%s".', kind);
end
end
