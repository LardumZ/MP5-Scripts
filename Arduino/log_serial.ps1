<#
.SYNOPSIS
    Interactive 115200-baud serial terminal & CSV telemetry logger for the MP5 Arduino PID controller.

.DESCRIPTION
    Connects to the Arduino Mega 2560, prints INFO/ERR responses cleanly to the console,
    and logs all 100 Hz `DATA,t_ms,ref_deg,theta_deg,x_mm,u_V,mode,lim` lines to a
    timestamped CSV file in `Pendulum experiments\`.

    Local commands (not sent to Arduino):
      new [label]  : Start a fresh timestamped CSV file without resetting the Arduino
      count        : Show number of DATA rows logged in the current file
      quit / exit  : Flush CSV, close COM port, and exit (Ctrl+C also exits cleanly)

.EXAMPLE
    .\Arduino\log_serial.ps1
    .\Arduino\log_serial.ps1 -Port COM4 -Label step_10deg
    .\Arduino\log_serial.ps1 -Port COM4 -EchoData
#>
param(
    [string]$Port     = "COM4",
    [int]$Baud        = 115200,
    [string]$OutDir   = "",
    [string]$Label    = "pid_test",
    [switch]$EchoData
)

$ErrorActionPreference = "Stop"

# Default output directory: <repo_root>\Pendulum experiments
if ([string]::IsNullOrWhiteSpace($OutDir)) {
    $repoRoot = Split-Path -Parent $PSScriptRoot
    $OutDir   = Join-Path $repoRoot "Pendulum experiments"
}
if (-not (Test-Path $OutDir)) {
    New-Item -ItemType Directory -Path $OutDir -Force | Out-Null
}

function New-CsvLogger {
    param([string]$Dir, [string]$RunLabel)
    $safeLabel = ($RunLabel -replace '[^A-Za-z0-9_\-]', '_')
    if ([string]::IsNullOrWhiteSpace($safeLabel)) { $safeLabel = "pid_test" }
    $stamp = Get-Date -Format "yyyyMMdd_HHmmss"
    $path  = Join-Path $Dir ("{0}_{1}.csv" -f $safeLabel, $stamp)
    $sw    = New-Object System.IO.StreamWriter($path, $false, [System.Text.Encoding]::ASCII)
    $sw.WriteLine("t_ms,ref_deg,theta_deg,x_mm,u_V,mode,lim")
    $sw.Flush()
    return [PSCustomObject]@{
        Path   = $path
        Writer = $sw
        Rows   = 0
    }
}

function Write-AsyncLine {
    param(
        [string]$Text,
        [ConsoleColor]$Color = [ConsoleColor]::Gray,
        [string]$CurrentInput = ""
    )
    # Clear current prompt line, print message, redraw prompt
    $width = 80
    try { $width = [Math]::Max(40, [Console]::WindowWidth - 1) } catch {}
    $blank = " " * [Math]::Min($width, $CurrentInput.Length + 4)
    [Console]::Write("`r$blank`r")
    Write-Host $Text -ForegroundColor $Color
    [Console]::Write("> $CurrentInput")
}

$sp     = $null
$logger = $null
$prevTreatCtrlC = $false

try {
    $sp = New-Object System.IO.Ports.SerialPort
    $sp.PortName     = $Port
    $sp.BaudRate     = $Baud
    $sp.Parity       = [System.IO.Ports.Parity]::None
    $sp.DataBits     = 8
    $sp.StopBits     = [System.IO.Ports.StopBits]::One
    $sp.ReadTimeout  = 50
    $sp.WriteTimeout = 500
    $sp.DtrEnable    = $true
    $sp.RtsEnable    = $true

    $sp.Open()
    $logger = New-CsvLogger -Dir $OutDir -RunLabel $Label

    Write-Host "Connected to $Port @ $Baud baud." -ForegroundColor Green
    Write-Host "Logging DATA to: $($logger.Path)" -ForegroundColor Green
    Write-Host "Commands: Arduino commands (z, r 10, s, t 1, t 0, p ..., status) | Local: new [label], count, quit (or Ctrl+C)" -ForegroundColor DarkGray
    Write-Host ""

    $prevTreatCtrlC = [Console]::TreatControlCAsInput
    [Console]::TreatControlCAsInput = $true

    $rxBuf    = ""
    $inputBuf = ""
    $running  = $true

    [Console]::Write("> ")

    while ($running) {
        # 1. Drain incoming serial bytes
        if ($sp.BytesToRead -gt 0) {
            $rxBuf += $sp.ReadExisting()
            while ($true) {
                $nlIdx = $rxBuf.IndexOf("`n")
                if ($nlIdx -lt 0) { break }
                $line  = $rxBuf.Substring(0, $nlIdx).Trim("`r")
                $rxBuf = $rxBuf.Substring($nlIdx + 1)

                if ([string]::IsNullOrWhiteSpace($line)) { continue }

                if ($line.StartsWith("DATA,")) {
                    $csvLine = $line.Substring(5)
                    $logger.Writer.WriteLine($csvLine)
                    $logger.Rows++
                    if (($logger.Rows % 50) -eq 0) {
                        $logger.Writer.Flush()
                    }
                    if ($EchoData) {
                        Write-AsyncLine -Text $line -Color DarkGray -CurrentInput $inputBuf
                    }
                } elseif ($line.StartsWith("ERR,")) {
                    Write-AsyncLine -Text $line -Color Red -CurrentInput $inputBuf
                } elseif ($line.StartsWith("INFO,")) {
                    Write-AsyncLine -Text $line -Color Cyan -CurrentInput $inputBuf
                } else {
                    Write-AsyncLine -Text $line -Color Yellow -CurrentInput $inputBuf
                }
            }
        }

        # 2. Handle non-blocking keyboard input
        while ([Console]::KeyAvailable) {
            $key = [Console]::ReadKey($true)

            # Ctrl+C -> clean exit
            if (($key.Modifiers -band [ConsoleModifiers]::Control) -and $key.Key -eq [ConsoleKey]::C) {
                [Console]::WriteLine("")
                $running = $false
                break
            }

            if ($key.Key -eq [ConsoleKey]::Enter) {
                [Console]::WriteLine("")
                $cmd = $inputBuf.Trim()
                $inputBuf = ""

                if ($cmd -eq "quit" -or $cmd -eq "exit") {
                    $running = $false
                    break
                } elseif ($cmd -eq "count") {
                    Write-Host "[LOCAL] Logged $($logger.Rows) DATA rows -> $($logger.Path)" -ForegroundColor Green
                } elseif ($cmd -eq "new" -or $cmd.StartsWith("new ")) {
                    $newLabel = if ($cmd.Length -gt 4) { $cmd.Substring(4).Trim() } else { $Label }
                    $logger.Writer.Flush()
                    $logger.Writer.Dispose()
                    Write-Host "[LOCAL] Closed $($logger.Path) ($($logger.Rows) rows)." -ForegroundColor Green
                    $logger = New-CsvLogger -Dir $OutDir -RunLabel $newLabel
                    Write-Host "[LOCAL] Now logging DATA to: $($logger.Path)" -ForegroundColor Green
                } elseif (-not [string]::IsNullOrWhiteSpace($cmd)) {
                    $sp.Write($cmd + "`n")
                }

                if ($running) {
                    [Console]::Write("> ")
                }
            } elseif ($key.Key -eq [ConsoleKey]::Backspace) {
                if ($inputBuf.Length -gt 0) {
                    $inputBuf = $inputBuf.Substring(0, $inputBuf.Length - 1)
                    [Console]::Write("`b `b")
                }
            } elseif ($key.KeyChar -ne [char]0 -and -not [char]::IsControl($key.KeyChar)) {
                $inputBuf += $key.KeyChar
                [Console]::Write($key.KeyChar)
            }
        }

        Start-Sleep -Milliseconds 5
    }
} finally {
    try { [Console]::TreatControlCAsInput = $prevTreatCtrlC } catch {}

    if ($null -ne $logger -and $null -ne $logger.Writer) {
        try {
            $logger.Writer.Flush()
            $logger.Writer.Dispose()
            Write-Host "Saved $($logger.Rows) DATA rows to: $($logger.Path)" -ForegroundColor Green
        } catch {}
    }

    if ($null -ne $sp) {
        try {
            if ($sp.IsOpen) { $sp.Close() }
            $sp.Dispose()
        } catch {}
    }
}
