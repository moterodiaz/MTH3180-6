function p = traveling_pulse_parameters()
%TRAVELING_PULSE_PARAMETERS Default fixed-end rope and initial pulse (SI).
%   The bump occupies [x0-width, x0+width], strictly inside [0,L].
p = struct('L',1,'T',1,'mu',1,'x0',0.25,'width',0.12,'amplitude',0.095);
end
