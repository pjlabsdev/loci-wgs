//! CRAM container compression header.

pub mod data_series_encodings;
pub(crate) mod encoding;
pub mod preservation_map;
mod tag_encodings;

pub(crate) use self::{
    data_series_encodings::DataSeriesEncodings, encoding::Encoding,
    preservation_map::PreservationMap, tag_encodings::TagEncodings,
};

use self::encoding::codec::{Byte, ByteArray, Integer};
use super::block;

/// A CRAM container compression header.
///
/// The compression header has three maps with information about how the data is compressed: a
/// preservation map, a data series encodings, and a tag encoding map.
#[derive(Clone, Debug, Default, Eq, PartialEq)]
pub struct CompressionHeader {
    pub(crate) preservation_map: PreservationMap,
    pub(crate) data_series_encodings: DataSeriesEncodings,
    pub(crate) tag_encodings: TagEncodings,
}

impl CompressionHeader {
    pub(crate) fn new(
        preservation_map: PreservationMap,
        data_series_encodings: DataSeriesEncodings,
        tag_encodings: TagEncodings,
    ) -> Self {
        Self {
            preservation_map,
            data_series_encodings,
            tag_encodings,
        }
    }

    /// Returns the external block that holds the quality scores and nothing else.
    pub(crate) fn quality_scores_block_content_id(&self) -> Option<block::ContentId> {
        let DataSeriesEncodings {
            bam_flags,
            cram_flags,
            reference_sequence_ids,
            read_lengths,
            alignment_starts,
            read_group_ids,
            names,
            mate_flags,
            mate_reference_sequence_ids,
            mate_alignment_starts,
            template_lengths,
            mate_distances,
            tag_set_ids,
            feature_counts,
            feature_codes,
            feature_position_deltas,
            deletion_lengths,
            stretches_of_bases,
            stretches_of_quality_scores,
            base_substitution_codes,
            insertion_bases,
            reference_skip_lengths,
            padding_lengths,
            hard_clip_lengths,
            soft_clip_bases,
            mapping_qualities,
            bases,
            quality_scores,
        } = &self.data_series_encodings;

        let Some(Byte::External { block_content_id }) = quality_scores.as_ref().map(|e| e.get())
        else {
            return None;
        };

        let integers = [
            bam_flags,
            cram_flags,
            reference_sequence_ids,
            read_lengths,
            alignment_starts,
            read_group_ids,
            mate_flags,
            mate_reference_sequence_ids,
            mate_alignment_starts,
            template_lengths,
            mate_distances,
            tag_set_ids,
            feature_counts,
            feature_position_deltas,
            deletion_lengths,
            reference_skip_lengths,
            padding_lengths,
            hard_clip_lengths,
            mapping_qualities,
        ];
        let bytes = [feature_codes, base_substitution_codes, bases];
        let byte_arrays = [
            names,
            stretches_of_bases,
            stretches_of_quality_scores,
            insertion_bases,
            soft_clip_bases,
        ];

        let byte_array_uses = |e: &Encoding<ByteArray>| match e.get() {
            ByteArray::ByteArrayLength {
                len_encoding,
                value_encoding,
            } => {
                integer_uses(len_encoding, *block_content_id)
                    || byte_uses(value_encoding, *block_content_id)
            }
            ByteArray::ByteArrayStop {
                block_content_id: id,
                ..
            } => id == block_content_id,
        };

        let is_shared = integers
            .into_iter()
            .flatten()
            .any(|e| integer_uses(e, *block_content_id))
            || bytes
                .into_iter()
                .flatten()
                .any(|e| byte_uses(e, *block_content_id))
            || byte_arrays.into_iter().flatten().any(byte_array_uses)
            || self.tag_encodings.values().any(byte_array_uses);

        (!is_shared).then_some(*block_content_id)
    }

    pub(crate) fn preservation_map(&self) -> &PreservationMap {
        &self.preservation_map
    }

    pub(crate) fn data_series_encodings(&self) -> &DataSeriesEncodings {
        &self.data_series_encodings
    }

    pub(crate) fn tag_encodings(&self) -> &TagEncodings {
        &self.tag_encodings
    }
}

fn integer_uses(encoding: &Encoding<Integer>, id: block::ContentId) -> bool {
    matches!(encoding.get(), Integer::External { block_content_id } if *block_content_id == id)
}

fn byte_uses(encoding: &Encoding<Byte>, id: block::ContentId) -> bool {
    matches!(encoding.get(), Byte::External { block_content_id } if *block_content_id == id)
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn test_quality_scores_block_content_id() {
        let mut header = CompressionHeader::default();
        assert!(header.quality_scores_block_content_id().is_none());

        let scores = || Some(Encoding::new(Byte::External { block_content_id: 12 }));
        header.data_series_encodings.quality_scores = scores();
        header.data_series_encodings.mapping_qualities =
            Some(Encoding::new(Integer::External { block_content_id: 11 }));
        assert_eq!(header.quality_scores_block_content_id(), Some(12));

        // shared with another data series
        header.data_series_encodings.bases = scores();
        assert!(header.quality_scores_block_content_id().is_none());
        header.data_series_encodings.bases = None;

        // shared with a tag
        header.tag_encodings.insert(
            1,
            Encoding::new(ByteArray::ByteArrayStop {
                stop_byte: 0,
                block_content_id: 12,
            }),
        );
        assert!(header.quality_scores_block_content_id().is_none());
    }
}
