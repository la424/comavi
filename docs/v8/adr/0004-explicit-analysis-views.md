# ADR 0004: Large assemblies require explicit analysis views

- Status: Accepted
- Date: 2026-11-02

## Context

Cryo-EM assemblies such as BAF bound to a nucleosome contain many protein,
histone, and DNA components. Running every chain against every other chain
creates biologically irrelevant comparisons and makes extreme values dependent
on the number of tested pairs.

## Decision

A source assembly is immutable provenance. FoldX and contact calculations operate
on named analysis views declaring:

- Included component instances.
- Target component.
- Explicit protein partner groups.
- Retained DNA/RNA chains.
- Retained ligands, ions, or cofactors.
- Supported analysis axes.

Protein-protein binding cannot be enabled without at least one explicit partner
group. Nucleic-acid binding requires an explicit target component.

## Consequences

- BAF ARP-module, ATPase-nucleosome, and scaffold questions can be analyzed as
  different views of one source structure.
- The scientific interpretation of every energy calculation is inspectable.
- Results from alternative conformational states remain sensitivity analyses,
  not additional unqualified votes.
