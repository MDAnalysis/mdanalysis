# Stale PR policy

## Version 1.0 (2026-11-30)

# Introduction

Currently (2026-11-30) the state of the [pull request tracker](https://github.com/MDAnalysis/mdanalysis/pull) has many PRs that are inactive, and yet remain linked to different issues.

This complicates library development and maintenance, when we have to distinguish between PRs that are likely to be merged soon, from those that are unlikely to ever be merged (and that could be picked up by someone else). 

This policy helps us focus attention on active pull requests and maintain a clean project workspace, by:

* clearly separating pull requests that are likely to be merged soon, from those that were attempted some time ago;  
* empowering  new contributors to open new PRs regarding issues that were attempted previously;  
* keeping the attempted but abandoned PRs easily findable;  
* giving us a mechanism to communicate with original PR authors, that the issues they attempted can now be solved by someone else.

# Policy Details
## Pull Request Lifecycle

* After 14 days without activity (commits, labels, comments), a reminder will be posted and the PR will be marked as *inactive*.   
* 14 days after the first warning, another warning message will be posted and the PR will be marked *stale*.  
* 7 days after a PR is marked as stale, it will be automatically closed if there is no additional activity.  
* Draft PRs and PRs marked by maintainers as *needs review*, *keep-open* and *historical* are exempt from the policy.

## Re-opening and Removing the *stale* and *inactive* labels

* The *stale* and *inactive* labels can be removed by a new comment to the PR or the addition of new code.
* If you are the author of a PR closed by this policy and wish to keep working on it, comment `/reopen` and it will be automatically reopened within 24 hours. Maintainers can also reopen any PR directly.


## Implementation

The policy is operated by two [GitHub stale actions](https://github.com/actions/stale) and, when necessary, core developers intervention.


# Best Practices

* Within reason, comment on and update your PRs regularly to prevent them from becoming stale. Note that, as per our [AI Policy](https://github.com/MDAnalysis/mdanalysis/blob/develop/AI_POLICY.md), comments are only permitted from humans.  
* Follow up promptly on stale warnings if the PR is still relevant  
* Maintainers and coredevs should mark PRs needing review as *needs review*

We expect to periodically review this policy and welcome discussions and input from all contributors via our [community channels](https://www.mdanalysis.org/community/).

