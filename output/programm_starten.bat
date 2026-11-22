@echo off
chcp 65001 >nul
title dna_analyzer_simple
cd /d "c:\Users\chahi\Desktop\c project"
"c:\Users\chahi\Desktop\c project\output\dna_analyzer_simple.exe"
set CPPSCHULUNG_CODE=%errorlevel%
echo.
if not "%CPPSCHULUNG_CODE%"=="0" echo Programm beendet mit Code %CPPSCHULUNG_CODE%
pause
exit
