function [speed, curvature, r2, added_lag, tie] = oscillation_shankTravel_funct(Ton, initial_window_ms, shank_pitch)
% oscillation_shankTravel_funct.m
%
% Description: How one event travels along the shanks, from the onset of each
%   shank. Used by OscillationEvents_Features for the real events and by
%   OscillationEvents_Classification for the null (shuffled shank onsets), so both
%   always get exactly the same math.
%     recruitment speed: shanks starting within initial_window_ms of the event onset
%       are initiating, every other participating shank is "new". Each new shank is
%       paired with the nearest shank that was active strictly earlier (2 equally
%       near: the one with the later onset), lag per step = onset difference / number of
%       shank steps between them, speed = shank_pitch / mean lag per step. Positive =
%       most new shanks were added toward higher shank numbers, negative = lower
%     curvature: quadratic fit of the onsets along the shanks, p2 * width^2 / onset range
%     R^2: linear fit of shank position against shank onset
%
% Inputs:
%   Ton (double, 1 x shanks, ms) - onset of each shank, NaN = shank not taking part.
%     Column = shank number = position on the probe
%   initial_window_ms (double, ms) - shanks this close to the earliest one are initiating
%   shank_pitch (double, mm) - distance between neighboring shanks
%
% Outputs:
%   speed (double, mm/ms) - signed recruitment speed, 0 = no new shanks
%   curvature (double) - > 0 = middle shanks first, < 0 = middle shanks last, 0 with
%     fewer than 3 shanks or all onsets within initial_window_ms of the earliest
%   r2 (double, 0-1) - -1 with fewer than 3 shanks or if all onsets are identical
%   added_lag (double, 1 x shanks, ms) - lag per step of each new shank, NaN = not a new shank
%   tie (logical) - as many new shanks toward higher as toward lower numbers (speed kept positive)
%
% Dependencies: none
%
% NOTE: a new shank exactly between two equally near shanks with the same onset has no
%   direction, so it counts for neither side (its lag still counts).

speed = 0;
curvature = 0;
r2 = -1;
added_lag = nan(size(Ton)); % [1 x shanks]
tie = false;

shks = find(isnan(Ton) == false); %participating shanks, low to high
T = Ton - min(Ton); %ms after the event onset, small numbers so the fits stay well behaved

%recruitment speed: pair every new shank with the nearest one that was already active
new = find(T > initial_window_ms); %NaN is never bigger, so only participating shanks
dirs = zeros(1,numel(new)); %1 = added toward higher shank numbers, -1 = lower, 0 = can't tell
for i = 1:numel(new)
    s = new(i);
    before = find(T < T(s)); %shanks active strictly earlier, never empty (the initiating ones are)
    steps = abs(before - s);
    near = before(steps == min(steps)); %1 shank, or 2 if they're equally near on both sides
    from = near(T(near) == max(T(near))); %the later onset of the two, still 2 if those tie as well
    added_lag(s) = (T(s) - T(from(1)))/min(steps); %ms per shank step
    if isscalar(from) == true
        dirs(i) = sign(s - from);
    end
end
if isempty(new) == false
    speed = shank_pitch/mean(added_lag(new)); %average the lags first, then convert
    if sum(dirs) < 0
        speed = -speed;
    end
    tie = sum(dirs) == 0;
end

%curvature and R^2 need 3 shanks
if numel(shks) >= 3
    t = T(shks)'; % [shanks x 1] ms
    x = (shks(:) - 1)*shank_pitch; %shank position, mm
    if max(t) > initial_window_ms
        pc = polyfit(x,t,2); %t = p2*x^2 + p1*x + p0
        curvature = pc(1)*(max(x) - min(x))^2/max(max(t),1); %max(t) = the onset range, the earliest is 0
    end
    if max(t) > 0
        pv = polyfit(t,x,1); %x = a + v*t
        r2 = 1 - sum((x - polyval(pv,t)).^2)/sum((x - mean(x)).^2);
    end
end
end
