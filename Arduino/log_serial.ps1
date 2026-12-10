<#
.SYNOPSIS
    Interactive 115200-baud serial terminal & CSV telemetry logger for the MP5 Arduino PID controller.

.DESCRIPTION
    Connects to the Arduino Mega 2560 with logging OFF by default (sends `t 0` after boot).
    Prints INFO/ERR responses cleanly to the console and logs `DATA,t_ms,ref_deg,theta_deg,x_mm,u_V,mode,lim`
    lines to timestamped CSV files in `Pendulum experiments\` only when logging or a step test is active.

    Local commands (not sent directly as raw Arduino commands):
      test <deg> [sec] [label] [ff=<V>] : Run an automated step test at <deg> (default 15 s):
                                 optionally sets stiction feedforward (`ff <V>`), starts CSV logging (`t 1`),
                                 captures 0.5 s baseline, sends `r <deg>`, logs for [sec] seconds, then stops
                                 motor (`s`), disables telemetry (`t 0`), closes the CSV, and prints a summary.
                                 Type `s` to abort early.
      log on [label]           : Start manual CSV logging (`t 1`) to a new timestamped file
      log off                  : Stop manual CSV logging (`t 0`) and close the CSV file
      count                    : Show logging status and rows saved in the current file
      quit / exit              : Stop logging, close COM port, and exit (Ctrl+C also exits cleanly)

.EXAMPLE
    .\Arduino\log_serial.ps1
    .\Arduino\log_serial.ps1 -Port COM4 -FF 0.8 -EchoData
#>
param(
    [string]$Port     = "COM4",
    [int]$Baud        = 115200,
    [string]$OutDir   = "",
    [string]$Label    = "pid_test",
    [double]$FF       = -1.0,
    [switch]$EchoData
)

$ErrorActionPreference = "Stop"
$inv = [System.Globalization.CultureInfo]::InvariantCulture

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
        T0Ms   = $null
    }
}

function Close-CsvLogger {
    param($LoggerObj)
    if ($null -ne $LoggerObj -and $null -ne $LoggerObj.Writer) {
        try {
            $LoggerObj.Writer.Flush()
            $LoggerObj.Writer.Dispose()
        } catch {}
    }
}

function Format-AngleLabel {
    param([double]$AngleDeg)
    $str = $AngleDeg.ToString("0.##", $inv)
    $str = $str.Replace("-", "m").Replace(".", "p")
    return "step_{0}deg" -f $str
}

function Write-AsyncLine {
    param(
        [string]$Text,
        [ConsoleColor]$Color = [ConsoleColor]::Gray,
        [string]$CurrentInput = ""
    )
    $width = 80
    try { $width = [Math]::Max(40, [Console]::WindowWidth - 1) } catch {}
    $blank = " " * [Math]::Min($width, $CurrentInput.Length + 4)
    [Console]::Write("`r$blank`r")
    Write-Host $Text -ForegroundColor $Color
    [Console]::Write("> $CurrentInput")
}

$sp             = $null
$logger         = $null
$logging        = $false
$activeTest     = $null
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

    Write-Host "Connected to $Port @ $Baud baud (logging OFF by default)." -ForegroundColor Green
    Write-Host "Waiting for Arduino boot..." -ForegroundColor DarkGray

    # Drain boot banner for ~1.6 s, then disable 100 Hz telemetry so idle traffic stays quiet
    $rxBuf = ""
    $bootDeadline = [DateTime]::UtcNow.AddMilliseconds(1600)
    while ([DateTime]::UtcNow -lt $bootDeadline) {
        if ($sp.BytesToRead -gt 0) {
            $rxBuf += $sp.ReadExisting()
            while ($true) {
                $nlIdx = $rxBuf.IndexOf("`n")
                if ($nlIdx -lt 0) { break }
                $line  = $rxBuf.Substring(0, $nlIdx).Trim("`r")
                $rxBuf = $rxBuf.Substring($nlIdx + 1)
                if ([string]::IsNullOrWhiteSpace($line)) { continue }
                if (-not $line.StartsWith("DATA,")) {
                    $col = if ($line.StartsWith("ERR,")) { [ConsoleColor]::Red } elseif ($line.StartsWith("INFO,")) { [ConsoleColor]::Cyan } else { [ConsoleColor]::Yellow }
                    Write-Host $line -ForegroundColor $col
                }
            }
        }
        Start-Sleep -Milliseconds 10
    }
    $sp.Write("t 0`n")
    if ($FF -ge 0.0) {
        if ($FF -le 5.0) {
            $ffStr = $FF.ToString("0.###", $inv)
            $sp.Write("ff $ffStr`n")
            Write-Host "Applied startup feedforward: ff $ffStr V" -ForegroundColor Green
        } else {
            Write-Host "Warning: -FF must be between 0 and 5 V (ignored: $FF)." -ForegroundColor Yellow
        }
    }

    Write-Host "Local commands: test <deg> [sec] [label] [ff=<V>] | log on [label] | log off | count | quit" -ForegroundColor DarkGray
    Write-Host "Arduino cmds  : z, r <deg>, s, clear, status, p <kp> <ki> <kd> [tf], ff <V>, c0, c1 <deg>, save" -ForegroundColor DarkGray
    Write-Host ""

    $prevTreatCtrlC = [Console]::TreatControlCAsInput
    [Console]::TreatControlCAsInput = $true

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
                    if ($logging -and $null -ne $logger) {
                        $csvLine = $line.Substring(5)
                        $parts   = $csvLine.Split(',')
                        if ($parts.Length -ge 1) {
                            $tVal = [long]0
                            if ([long]::TryParse($parts[0], [ref]$tVal)) {
                                if ($null -eq $logger.T0Ms) {
                                    $logger.T0Ms = $tVal
                                }
                                $parts[0] = ($tVal - $logger.T0Ms).ToString($inv)
                                $csvLine  = [string]::Join(',', $parts)
                            }
                        }
                        $logger.Writer.WriteLine($csvLine)
                        $logger.Rows++
                        if (($logger.Rows % 50) -eq 0) {
                            $logger.Writer.Flush()
                        }

                        # Track quick stats during automated step test
                        if ($null -ne $activeTest -and $activeTest.StepSent) {
                            if ($parts.Length -ge 4) {
                                $th = 0.0
                                $xm = 0.0
                                if ([double]::TryParse($parts[2], [System.Globalization.NumberStyles]::Float, $inv, [ref]$th)) {
                                    $activeTest.LastTheta = $th
                                    if ($null -eq $activeTest.PeakTheta) {
                                        $activeTest.PeakTheta = $th
                                    } elseif ($activeTest.Angle -ge 0 -and $th -gt $activeTest.PeakTheta) {
                                        $activeTest.PeakTheta = $th
                                    } elseif ($activeTest.Angle -lt 0 -and $th -lt $activeTest.PeakTheta) {
                                        $activeTest.PeakTheta = $th
                                    }
                                }
                                if ([double]::TryParse($parts[3], [System.Globalization.NumberStyles]::Float, $inv, [ref]$xm)) {
                                    $activeTest.LastX = $xm
                                }
                            }
                        }
                    }
                    if ($EchoData) {
                        Write-AsyncLine -Text $line -Color DarkGray -CurrentInput $inputBuf
                    }
                } elseif ($line.StartsWith("ERR,")) {
                    Write-AsyncLine -Text $line -Color Red -CurrentInput $inputBuf
                    if ($null -ne $activeTest -and $line -like "*ESTOP*") {
                        $sp.Write("t 0`n")
                        $savedPath = $logger.Path
                        $savedRows = $logger.Rows
                        Close-CsvLogger $logger
                        $logger     = $null
                        $logging    = $false
                        $activeTest = $null
                        Write-AsyncLine -Text "[TEST] Stopped due to E-STOP. Saved $savedRows rows -> $savedPath" -Color Red -CurrentInput $inputBuf
                    }
                } elseif ($line.StartsWith("INFO,")) {
                    Write-AsyncLine -Text $line -Color Cyan -CurrentInput $inputBuf
                } else {
                    Write-AsyncLine -Text $line -Color Yellow -CurrentInput $inputBuf
                }
            }
        }

        # 2. Advance automated step test state machine
        if ($null -ne $activeTest) {
            $now = [DateTime]::UtcNow
            if (-not $activeTest.StepSent) {
                if (($now - $activeTest.StartTime).TotalSeconds -ge $activeTest.PreStepSec) {
                    $angleStr = $activeTest.Angle.ToString("0.###", $inv)
                    $sp.Write("r $angleStr`n")
                    $activeTest.StepSent = $true
                    $activeTest.StepTime = $now
                    Write-AsyncLine -Text ("[TEST] Step sent: r {0} (logging {1} s; type 's' to abort)" -f $angleStr, $activeTest.DurationSec.ToString("0.#", $inv)) -Color Green -CurrentInput $inputBuf
                }
            } else {
                if (($now - $activeTest.StepTime).TotalSeconds -ge $activeTest.DurationSec) {
                    $sp.Write("s`n")
                    $sp.Write("t 0`n")
                    $savedPath = $logger.Path
                    $savedRows = $logger.Rows
                    $peakStr   = if ($null -ne $activeTest.PeakTheta) { $activeTest.PeakTheta.ToString("0.00", $inv) } else { "n/a" }
                    $finalStr  = if ($null -ne $activeTest.LastTheta) { $activeTest.LastTheta.ToString("0.00", $inv) } else { "n/a" }
                    $xStr      = if ($null -ne $activeTest.LastX)     { $activeTest.LastX.ToString("0.00", $inv) }     else { "n/a" }
                    Close-CsvLogger $logger
                    $logger     = $null
                    $logging    = $false
                    $activeTest = $null
                    Write-AsyncLine -Text ("[TEST] Done! {0} rows | peak={1} deg, final={2} deg, x={3} mm -> {4}" -f $savedRows, $peakStr, $finalStr, $xStr, $savedPath) -Color Green -CurrentInput $inputBuf
                }
            }
        }

        # 3. Handle non-blocking keyboard input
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
                $cmdLower = $cmd.ToLowerInvariant()

                if ($cmdLower -eq "quit" -or $cmdLower -eq "exit") {
                    $running = $false
                    break
                } elseif ($cmdLower -eq "count") {
                    if ($logging -and $null -ne $logger) {
                        Write-Host "[LOCAL] Logging ON: $($logger.Rows) DATA rows -> $($logger.Path)" -ForegroundColor Green
                    } else {
                        Write-Host "[LOCAL] Logging OFF." -ForegroundColor DarkGray
                    }
                } elseif ($cmdLower -eq "log off") {
                    $sp.Write("t 0`n")
                    if ($null -ne $logger) {
                        $savedPath = $logger.Path
                        $savedRows = $logger.Rows
                        Close-CsvLogger $logger
                        $logger  = $null
                        $logging = $false
                        Write-Host "[LOCAL] Logging OFF. Saved $savedRows rows -> $savedPath" -ForegroundColor Green
                    } else {
                        $logging = $false
                        Write-Host "[LOCAL] Logging is already OFF." -ForegroundColor DarkGray
                    }
                    $activeTest = $null
                } elseif ($cmdLower -eq "log on" -or $cmdLower.StartsWith("log on ")) {
                    if ($null -ne $activeTest) {
                        Write-Host "[LOCAL] A test is already running. Type 's' to abort it first." -ForegroundColor Yellow
                    } else {
                        $runLabel = if ($cmd.Length -gt 7) { $cmd.Substring(7).Trim() } else { $Label }
                        if ($null -ne $logger) {
                            Close-CsvLogger $logger
                        }
                        $logger  = New-CsvLogger -Dir $OutDir -RunLabel $runLabel
                        $logging = $true
                        $sp.Write("t 1`n")
                        Write-Host "[LOCAL] Logging ON -> $($logger.Path)" -ForegroundColor Green
                    }
                } elseif ($cmdLower -eq "test" -or $cmdLower.StartsWith("test ")) {
                    $tokens = $cmd.Split([char[]]@(' ', "`t"), [System.StringSplitOptions]::RemoveEmptyEntries)
                    $posArgs = New-Object System.Collections.Generic.List[string]
                    $ffOpt   = $null
                    $ffErr   = $false

                    for ($i = 1; $i -lt $tokens.Length; $i++) {
                        $tok = $tokens[$i]
                        if ($tok.ToLowerInvariant().StartsWith("ff=")) {
                            $ffRaw = $tok.Substring(3)
                            $ffVal = 0.0
                            if ([double]::TryParse($ffRaw, [System.Globalization.NumberStyles]::Float, $inv, [ref]$ffVal) -and $ffVal -ge 0.0 -and $ffVal -le 5.0) {
                                $ffOpt = $ffVal
                            } else {
                                Write-Host "[LOCAL] Invalid ff value '$ffRaw' (must be 0..5 V)." -ForegroundColor Red
                                $ffErr = $true
                            }
                        } else {
                            $posArgs.Add($tok)
                        }
                    }

                    if ($ffErr) {
                        # Error already printed
                    } elseif ($posArgs.Count -lt 1) {
                        Write-Host "[LOCAL] Usage: test <angle_deg> [duration_sec=15] [label] [ff=<0..5V>]" -ForegroundColor Yellow
                    } else {
                        $angleVal = 0.0
                        $durVal   = 15.0
                        $okAngle  = [double]::TryParse($posArgs[0], [System.Globalization.NumberStyles]::Float, $inv, [ref]$angleVal)
                        $okDur    = $true
                        if ($posArgs.Count -ge 2) {
                            $okDur = [double]::TryParse($posArgs[1], [System.Globalization.NumberStyles]::Float, $inv, [ref]$durVal)
                        }

                        if (-not $okAngle -or [Math]::Abs($angleVal) -gt 170.0) {
                            Write-Host "[LOCAL] Invalid angle '$($posArgs[0])' (must be between -170 and 170 deg)." -ForegroundColor Red
                        } elseif (-not $okDur -or $durVal -le 0.0 -or $durVal -gt 600.0) {
                            Write-Host "[LOCAL] Invalid duration '$($posArgs[1])' (must be > 0 and <= 600 s)." -ForegroundColor Red
                        } else {
                            $testLabel = if ($posArgs.Count -ge 3) { $posArgs[2] } else { Format-AngleLabel $angleVal }
                            if ($null -ne $ffOpt) {
                                $ffTag = $ffOpt.ToString("0.##", $inv).Replace(".", "p")
                                if ($posArgs.Count -lt 3) {
                                    $testLabel = "{0}_ff{1}V" -f $testLabel, $ffTag
                                }
                                $sp.Write(("ff {0}`n" -f $ffOpt.ToString("0.###", $inv)))
                            }
                            if ($null -ne $logger) {
                                Close-CsvLogger $logger
                            }
                            $logger  = New-CsvLogger -Dir $OutDir -RunLabel $testLabel
                            $logging = $true
                            $activeTest = [PSCustomObject]@{
                                Angle       = $angleVal
                                DurationSec = $durVal
                                PreStepSec  = 0.5
                                StartTime   = [DateTime]::UtcNow
                                StepSent    = $false
                                StepTime    = $null
                                PeakTheta   = $null
                                LastTheta   = $null
                                LastX       = $null
                            }
                            $sp.Write("t 1`n")
                            $ffNote = if ($null -ne $ffOpt) { ", ff=$($ffOpt.ToString('0.###', $inv)) V" } else { "" }
                            Write-Host ("[TEST] Starting {0} deg step test ({1} s + 0.5 s baseline{2}) -> {3}" -f $angleVal.ToString("0.###", $inv), $durVal.ToString("0.#", $inv), $ffNote, $logger.Path) -ForegroundColor Green
                        }
                    }
                } elseif (($cmdLower -eq "s" -or $cmdLower -eq "stop") -and $null -ne $activeTest) {
                    $sp.Write("s`n")
                    $sp.Write("t 0`n")
                    $savedPath = $logger.Path
                    $savedRows = $logger.Rows
                    Close-CsvLogger $logger
                    $logger     = $null
                    $logging    = $false
                    $activeTest = $null
                    Write-Host "[TEST] Aborted by user. Saved $savedRows rows -> $savedPath" -ForegroundColor Yellow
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

    if ($null -ne $sp -and $sp.IsOpen) {
        try {
            if ($null -ne $activeTest) { $sp.Write("s`n") }
            $sp.Write("t 0`n")
        } catch {}
    }

    if ($null -ne $logger -and $null -ne $logger.Writer) {
        $savedPath = $logger.Path
        $savedRows = $logger.Rows
        Close-CsvLogger $logger
        Write-Host "Saved $savedRows DATA rows to: $savedPath" -ForegroundColor Green
    }

    if ($null -ne $sp) {
        try {
            if ($sp.IsOpen) { $sp.Close() }
            $sp.Dispose()
        } catch {}
    }
}
