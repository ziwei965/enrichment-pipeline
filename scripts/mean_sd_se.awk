# input: one numeric value per line
# output: mean sd se n
{
  x = $1 + 0
  n++
  sum += x
  sumsq += x*x
}
END{
  if(n==0){ print "NA\tNA\tNA\t0"; exit }
  mean = sum / n
  var = (sumsq / n) - (mean * mean)
  if(var < 0) var = 0
  sd = sqrt(var)
  se = sd / sqrt(n)
  printf "%.10g\t%.10g\t%.10g\t%d\n", mean, sd, se, n
}

