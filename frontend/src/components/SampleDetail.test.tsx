import { beforeEach, describe, expect, it, vi } from 'vitest';
import { render, screen, waitFor } from '@testing-library/react';
import { SampleDetail } from './SampleDetail';
import {
  classificationFixture,
  sampleDetailFixture,
  saturatedClassificationFixture,
} from '../test/fixtures';

/**
 * The scientific property under test: the risk score is an additive sum clamped to
 * [0, 100], but the attainable sum is 165. Any sample detecting the high-weight
 * virulence categories therefore reaches the ceiling, and two saturated samples with
 * different underlying sums both report 100 (F34). Presenting that ceiling as a plain
 * measurement would assert an equality the model does not support, so the detail view
 * must mark a saturated score as a lower bound and must surface the caveats the
 * classifier attaches.
 *
 * Recharts reports zero width in jsdom, so chart geometry is not observable. These
 * assertions target the score text, the risk badge and the caveat list — the disclosure
 * is visible in all three.
 */

const mockGetSample = vi.fn();
const mockGetClassification = vi.fn();
const mockGetHits = vi.fn();

vi.mock('../api/client', () => ({
  getSample: (id: number, signal?: AbortSignal) => mockGetSample(id, signal),
  getClassification: (id: number, signal?: AbortSignal) => mockGetClassification(id, signal),
  getHits: (id: number, type: string, signal?: AbortSignal) => mockGetHits(id, type, signal),
  startAnalysis: vi.fn(),
  reportUrl: (id: number) => `/api/samples/${id}/report`,
}));

describe('SampleDetail', () => {
  beforeEach(() => {
    mockGetSample.mockReset();
    mockGetClassification.mockReset();
    mockGetHits.mockReset();
    mockGetSample.mockResolvedValue(sampleDetailFixture);
    mockGetHits.mockResolvedValue({ items: [], total: 0, limit: 50, offset: 0 });
  });

  describe('when the risk score is NOT saturated', () => {
    beforeEach(() => {
      mockGetClassification.mockResolvedValue(classificationFixture);
    });

    it('presents the score as a plain measurement with no lower-bound marker', async () => {
      render(<SampleDetail sampleId={1} onAnalysisComplete={vi.fn()} />);
      const score = await screen.findByText(/\/ 100/);
      expect(score.textContent).not.toContain('\u2265');
      expect(score.textContent).not.toMatch(/saturat/i);
    });
  });

  describe('when the risk score IS saturated', () => {
    beforeEach(() => {
      mockGetClassification.mockResolvedValue(saturatedClassificationFixture);
    });

    it('marks the score as a lower bound rather than a measurement', async () => {
      render(<SampleDetail sampleId={1} onAnalysisComplete={vi.fn()} />);
      const score = await screen.findByText(/\/ 100/);
      expect(score.textContent).toContain('\u2265');
      expect(score.textContent).toMatch(/saturated/i);
      expect(score.textContent).toMatch(/lower bound/i);
    });

    it('renders every caveat the classifier attached', async () => {
      render(<SampleDetail sampleId={1} onAnalysisComplete={vi.fn()} />);
      await waitFor(() => {
        expect(mockGetClassification).toHaveBeenCalled();
      });
      for (const caveat of saturatedClassificationFixture.caveats) {
        expect(await screen.findByText(caveat)).toBeTruthy();
      }
    });

    it('states the unclamped sum so two saturated samples are distinguishable', async () => {
      render(<SampleDetail sampleId={1} onAnalysisComplete={vi.fn()} />);
      await waitFor(() => {
        expect(mockGetClassification).toHaveBeenCalled();
      });
      const unclamped = String(saturatedClassificationFixture.risk_score_unclamped);
      const body = document.body.textContent ?? '';
      expect(body).toContain(unclamped.split('.')[0] as string);
    });

    it('passes the saturation flag to the risk badge', async () => {
      render(<SampleDetail sampleId={1} onAnalysisComplete={vi.fn()} />);
      await waitFor(() => {
        expect(mockGetClassification).toHaveBeenCalled();
      });
      const badge = document.querySelector('[data-saturated="true"]');
      expect(badge).not.toBeNull();
    });
  });
});
