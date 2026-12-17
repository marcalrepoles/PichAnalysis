param(
    [Parameter(Mandatory=$true)][string]$DesktopPath,
    [Parameter(Mandatory=$true)][string]$StartMenuPath
)
$ErrorActionPreference = 'Stop'
$shell = New-Object -ComObject WScript.Shell
$results = foreach ($item in @(
    @{ Name = 'Desktop'; Path = $DesktopPath },
    @{ Name = 'Start Menu'; Path = $StartMenuPath }
)) {
    $exists = Test-Path -LiteralPath $item.Path -PathType Leaf
    if ($exists) {
        $shortcut = $shell.CreateShortcut($item.Path)
        [pscustomobject]@{
            Name = $item.Name
            Path = $item.Path
            Exists = $true
            TargetPath = $shortcut.TargetPath
            Arguments = $shortcut.Arguments
            WorkingDirectory = $shortcut.WorkingDirectory
            IconLocation = $shortcut.IconLocation
        }
    } else {
        [pscustomobject]@{ Name = $item.Name; Path = $item.Path; Exists = $false }
    }
}
ConvertTo-Json -InputObject @($results) -Depth 3 -Compress
