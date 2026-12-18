function value=scan_psnr(image,reference)
% Same peak convention as XH201202/lib/difference.m for nonzero real objects.
% Use a distinct name so a local psnr.m cannot change the study scores.
mse=mean((image(:)-reference(:)).^2);
value=10*log10(max(reference(:))^2/mse);
end
