/** Settings of the step-2 assembly box: defaults, validation and the request body. No React. */
import type { FlyeMode, FlyeOptions, FlyeReadType } from '../types/api';

/**
 * Settings of a manual Flye or Unicycler run. Every default is the configuration used in
 * the thesis evaluation (config/settings.py), so leaving them unchanged reproduces it.
 */
export interface AssemblySettingsValue {
  readonly minReadLength: number;
  readonly readType: FlyeReadType;
  readonly mode: FlyeMode;
  /** Expected genome size in Mb as typed; empty keeps the server default (5 Mb). */
  readonly genomeMb: string;
  /** 'auto' lets Flye choose the overlap from the read lengths. */
  readonly minOverlap: number | 'auto';
  readonly iterations: number;
}

export const DEFAULT_ASSEMBLY_SETTINGS: AssemblySettingsValue = {
  minReadLength: 1000,
  readType: 'nano-raw',
  mode: 'metagenome',
  genomeMb: '',
  minOverlap: 1000,
  iterations: 1,
};

/** Flye's default --genome-size on the server (FLYE_GENOME_SIZE = "5m"). */
export const DEFAULT_GENOME_BP = 5_000_000;
/** Flye accepts no minimum overlap below this (Flye 2.9.5). */
export const FLYE_MIN_OVERLAP_FLOOR = 1000;
export const READ_LENGTH_CHOICES = [500, 1000, 2000, 5000] as const;
export const OVERLAP_CHOICES = [1000, 2000, 3000, 5000] as const;

/** Error message for the typed genome size, or null when it is empty or valid. */
export function genomeSizeError(genomeMb: string): string | null {
  if (genomeMb.trim() === '') return null;
  const size = Number(genomeMb);
  return Number.isFinite(size) && size >= 0.1 && size <= 20
    ? null : 'Enter an expected genome size between 0.1 and 20 Mb, or leave it empty.';
}

/** Request fields for the assembly step; nothing for "no assembly" or the automatic rule. */
export function assemblySettingsBody(assembler: string, value: AssemblySettingsValue):
  { min_read_length?: number; flye?: FlyeOptions } {
  if (assembler === 'unicycler') return { min_read_length: value.minReadLength };
  if (assembler !== 'flye') return {};
  const genome = value.genomeMb.trim() === '' || genomeSizeError(value.genomeMb) !== null
    ? {} : { genome_size_bp: Math.round(Number(value.genomeMb) * 1_000_000) };
  return {
    min_read_length: value.minReadLength,
    flye: {
      read_type: value.readType,
      mode: value.mode,
      ...genome,
      min_overlap: value.minOverlap === 'auto' ? null : value.minOverlap,
      iterations: value.iterations,
    },
  };
}

export function isDefaultSettings(assembler: string, value: AssemblySettingsValue): boolean {
  const d = DEFAULT_ASSEMBLY_SETTINGS;
  if (value.minReadLength !== d.minReadLength) return false;
  return assembler !== 'flye' || (value.readType === d.readType && value.mode === d.mode &&
    value.genomeMb.trim() === '' && value.minOverlap === d.minOverlap && value.iterations === d.iterations);
}

