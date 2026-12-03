%function plots the generated range-doppler map
function plot_rd(RD_dB, range_axis, velocity_axis)
figure;
imagesc(velocity_axis,range_axis,RD_dB); axis xy;
clim([-60 0]);
colorbar
xlabel('Velocity(m/s)'); ylabel('Range (m)'); title('Range-Doppler map (dB)')
end
