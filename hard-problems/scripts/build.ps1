$ErrorActionPreference = 'Stop'
$lock = $null
Push-Location (Join-Path $PSScriptRoot '..\tex')
try {
    $lock = [IO.File]::Open((Join-Path $PWD 'main.build.lock'),'OpenOrCreate','ReadWrite','None')
    $opts = @('-interaction=nonstopmode','-halt-on-error','-file-line-error','main.tex')
    $prev = ''
    foreach ($pass in 1..4) {
        & xelatex @opts
        if ($LASTEXITCODE) { throw "XeLaTeX pass $pass failed" }
        $files = @('main.aux','main.toc') | Where-Object { Test-Path $_ }
        $state = (Get-FileHash $files).Hash -join '/'
        if ($prev -eq $state -and $pass -ge 2) { break }
        $prev = $state
    }
    $bad = Select-String -Path main.log -Pattern 'LaTeX Error|ignored error|Infinite glue shrinkage|Undefined control sequence|Missing character|undefined references|undefined citations|Warning: .*undefined|multiply.defined|Label\(s\) may have changed'
    if ($bad) {
        Write-Warning "Build warnings/errors detected:"
        $bad | ForEach-Object { Write-Output $_.Line }
    }
    Select-String -Path main.log -Pattern 'Overfull|Output written'
    Copy-Item main.pdf (Join-Path $PSScriptRoot '..\General_Physics_II_Hard_Problems.pdf') -Force
    Write-Output "PDF copied to General_Physics_II_Hard_Problems.pdf"
} finally {
    if ($lock) { $lock.Dispose(); Remove-Item -LiteralPath 'main.build.lock' -ErrorAction SilentlyContinue }
    Pop-Location
}
