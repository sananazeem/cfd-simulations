@echo off
set LOCALHOST=%COMPUTERNAME%
if /i "%LOCALHOST%"=="DESKTOP-38A9L7R" (taskkill /f /pid 18024)
if /i "%LOCALHOST%"=="DESKTOP-38A9L7R" (taskkill /f /pid 9932)

del /F cleanup-ansys-DESKTOP-38A9L7R-9932.bat
