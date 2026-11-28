function make_video(output_dir)
%MAKE_VIDEO Render three independent videos and matching peak-energy PNGs.
% The supplied local previews were rendered with a Python numerical mirror
% because MATLAB was unavailable. Run test_string; make_video in MATLAB
% to validate and regenerate them using this implementation.
if nargin == 0
    output_dir = fileparts(mfilename('fullpath'));
end
if ~isfolder(output_dir)
    mkdir(output_dir);
end
cases = string_modes();
for k = 1:numel(cases)
    s = cases(k);
    fprintf('Rendering n=%d, mode %d, omega=%.6f rad/s\n',s.p.n,s.mode,s.omega);
    filename = fullfile(output_dir,sprintf('n3_mode%d.mp4',s.mode));
    animate_string(s.t,s.V,s.p,filename,[],s.mode,s.omega);
end
end
