/*
 * ITS2 — Mosquito ITS2 Species Identification Pipeline
 *
 * Entry point.  All logic lives in workflows/its2.nf.
 */

include { ITS2_WORKFLOW } from './workflows/its2'

workflow {
    ITS2_WORKFLOW()
}
