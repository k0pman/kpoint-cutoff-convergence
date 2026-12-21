#!/usr/bin/perl
# Optional MaterialsScript helper for Materials Studio users.
#
# Runs single-point CASTEP Energy calculations over a cutoff sweep and a
# k-point-separation sweep on one imported structure. The canonical, fully
# tested engine is scripts/convergence.py (command-line CASTEP); this template
# is for the Materials Studio GUI / MCP runner, where CASTEP is driven through
# Modules->CASTEP.
#
# Usage:
#   RunMatScript.bat ms_convergence.pl --structure structure.xsd \
#       --workdir ms_runs --cutoffs 400,500,600,700,800,900,1000 \
#       --kseps 0.08,0.06,0.05,0.04,0.03 --fixed-cutoff 900 --fixed-ksep 0.04
#
# MaterialsScript property names (TotalEnergy, KPointSeparation) can vary
# slightly between Materials Studio versions; verify with one short run.

use strict;
use warnings;
use Getopt::Long;
use MaterialsScript qw(:all);

my $structure   = "";
my $workdir     = "ms_convergence";
my $functional  = "PBE";
my $task        = "Energy";
my $cutoffs_csv = "400,500,600,700,800,900,1000";
my $kseps_csv   = "0.08,0.06,0.05,0.04,0.03";
my $fixed_cutoff = 900;
my $fixed_ksep   = 0.04;

GetOptions(
    "structure=s"    => \$structure,
    "workdir=s"      => \$workdir,
    "functional=s"   => \$functional,
    "task=s"         => \$task,
    "cutoffs=s"      => \$cutoffs_csv,
    "kseps=s"        => \$kseps_csv,
    "fixed-cutoff=f" => \$fixed_cutoff,
    "fixed-ksep=f"   => \$fixed_ksep,
) or die "Bad options.\n";
die "--structure is required.\n" unless $structure;

mkdir $workdir unless -d $workdir;

my $doc = Documents->Import($structure);
my @cutoffs = split /,/, $cutoffs_csv;
my @kseps   = split /,/, $kseps_csv;

open(my $fh, ">", "$workdir/ms_results.csv") or die "Cannot write results: $!\n";
print $fh "kind,parameter,cutoff_eV,kpoint_separation,energy_eV\n";

sub run_case {
    my ($kind, $param, $cutoff, $ksep) = @_;
    my $results = eval {
        Modules->CASTEP->Energy->Run(
            $doc,
            Settings(
                Task             => $task,
                XCFunctional     => $functional,
                EnergyCutoff     => $cutoff,
                KPointSeparation => $ksep,
            )
        );
    };
    if ($@) {
        print STDERR "ERROR $kind $param: $@\n";
        print $fh "$kind,$param,$cutoff,$ksep,ERROR\n";
        return;
    }
    my $energy = eval { $results->TotalEnergy };
    $energy = "NA" unless defined $energy;
    print $fh "$kind,$param,$cutoff,$ksep,$energy\n";
    print "done $kind $param energy=$energy\n";
}

for my $c (@cutoffs) {
    run_case("cutoff", $c, $c, $fixed_ksep);
}
for my $s (@kseps) {
    run_case("kpoints", $s, $fixed_cutoff, $s);
}

close($fh);
print "Wrote $workdir/ms_results.csv\n";
