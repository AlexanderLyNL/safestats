## Test environments
* local macOS 15.7.9 M1 install, R 4.5.2
* devtools::check()
* devtools::release_checks()
* devtools::check_mac_release()
* devtools::check_win_release()
* rhub via Github Actions

## R CMD check results
There were no ERRORs, or WARNINGs. There was 1 NOTE. devtools::check_win_release() 
flags my email address again. I still don't understand why. 

## Downstream dependencies
* xfun::rev_check
No reverse dependencies to be checked for the package safestats. 
