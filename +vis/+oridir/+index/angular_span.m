function span = angular_span(angles)
% ANGULAR_SPAN - the smallest arc of the circle that holds a set of angles
%
% SPAN = vis.oridir.index.angular_span(ANGLES)
%
% Returns the length, in degrees, of the shortest arc of the circle that
% contains every angle in ANGLES (degrees). It is 360 minus the largest gap
% between neighbouring angles once they are wrapped to [0, 360) and sorted,
% counting the gap that wraps around from the last angle back to the first.
% It does not depend on where the set starts: [0 45 90 135] and
% [270 315 0 45] both span 135 degrees.
%
% A set of stimulus angles spans less than 180 degrees only if it samples
% orientation alone; a set that spans 180 degrees or more samples direction
% (two of its angles may be opposite directions of one orientation).
%
% Example:
%   vis.oridir.index.angular_span([0 45 90 135])        % 135
%   vis.oridir.index.angular_span(-157.5:22.5:180)      % 337.5
%   vis.oridir.index.angular_span(0:45:180)             % 180
%
% See also: vis.oridir.index.normalize_respstruct

a = sort(mod(angles(:)', 360));
if isempty(a)
	span = 0;
	return;
end;
gaps = diff([a a(1)+360]);
span = 360 - max(gaps);
