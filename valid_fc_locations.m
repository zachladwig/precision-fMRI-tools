function valid = valid_fc_locations(data)

sd = std(data, 0, 2);
finite = all(isfinite(data), 2) & isfinite(sd);
typical_sd = median(sd(finite & sd > 0));
valid = finite & sd > typical_sd * 1e-8;

end