function hidden = behind_planet(r, target, R)
%BEHIND_PLANET  True where a planet of radius R at the origin hides TARGET.
%
% r: 2-by-n positions of the spacecraft. The target (Sun or Earth) is far
% away, so the hidden region is a strip of half-width R behind the planet.

u      = target(:) / norm(target);
along  = u(1)*r(1, :) + u(2)*r(2, :);
across = u(1)*r(2, :) - u(2)*r(1, :);
hidden = along < 0 & abs(across) < R;
end
